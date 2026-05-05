%% ========================================================================
%  OTFS-ISAC Delay-Doppler Sensing Simulation  (v2 — UAV Toolbox + PPP)
%  ========================================================================
%  PURPOSE:
%    UAV1 (ego) transmits a single pilot impulse in the DD grid.
%    Neighbor UAVs are placed randomly via a Poisson Point Process (PPP)
%    inside the sensing radius Rs = 500 m (per ISAC_Parameters_Proposal_1).
%    UAV Toolbox (uavScenario / uavPlatform) is used to model UAV states
%    and compute range + radial velocity geometrically from 3D positions.
%
%  KEY CHANGES FROM v1:
%    1) DD grid parameters corrected to match Parameter Proposal exactly:
%         M=512, N=256, df=60 kHz, fc=24 GHz
%         delta_R = 4.88 m, delta_v = 1.46 m/s
%         Sensing radius Rs = 500 m  => max delay bin ~= 102
%         vrel,max   = 60 m/s       => Doppler bins k in [-41, +41]
%    2) Neighbor UAV (x,y,z) positions drawn from PPP in 3D volume
%         V = [-Rs, Rs]^2 x [hmin, hmax], with minimum separation dmin=30m
%    3) Radial velocities computed from random waypoint velocity vectors
%         (each UAV speed Uniform[vmin, vmax]; heading random)
%    4) UAV Toolbox used: uavScenario + uavPlatform to represent UAV states
%    5) Plots now show the FULL DD grid extent with Rs and vrel,max overlaid
%
%  SIGNAL CHAIN:
%    DD pilot -> ISFFT -> Heisenberg -> per-symbol circular conv -> Wigner
%    -> SFFT -> peak detection
%
%  REQUIRES: UAV Toolbox (uav System Toolbox)
%  ========================================================================

clear; clc; close all;
rng(42);

%% =====================================================================
%  SECTION 1: SYSTEM PARAMETERS  (from ISAC_Parameters_Proposal_1.pdf)
%  =====================================================================

c        = 299792458;       % Speed of light [m/s]
fc       = 24e9;            % Carrier frequency [Hz] — 24 GHz optimal
lambda_c = c / fc;          % Wavelength = 12.5 mm

M        = 512;             % Delay bins  (subcarriers)
N        = 256;             % Doppler bins (OTFS symbols per frame)
deltaF   = 60e3;            % Subcarrier spacing [Hz]

B        = M * deltaF;      % Bandwidth  = 30.72 MHz
T        = 1 / deltaF;      % OFDM symbol duration = 1/60kHz
Tf       = N * T;           % Frame duration = 4.267 ms

% DD resolutions — exact proposal values
delta_R  = c / (2 * B);     % Range resolution  = 4.88 m
delta_v  = lambda_c / (2 * Tf); % Velocity resolution = 1.46 m/s

% Physical scenario limits from Parameter Proposal
Rs       = 500;             % Sensing radius [m]
vmax_uav = 30;              % Per-UAV max speed [m/s]
vrel_max = 2 * vmax_uav;    % Max radial closure speed [m/s] = 60

% DD grid coverage sanity checks (printed below)
R_grid_max = M * delta_R;               % Full delay axis = 2499 m
v_grid_max = (N/2) * delta_v;           % Full velocity axis = 187 m/s
l_Rs_max   = floor(Rs / delta_R);       % Max delay bin within Rs  ~ 102
k_vrel_max = floor(vrel_max / delta_v); % Max Doppler bin for 60 m/s ~ 41

% CP and frame
CP_length  = 16;
numFrames  = 1;
SNR_dB     = 25;

% 3D airspace (paper Section III)
Lx = 1000; Ly = 1000;      % Horizontal extent [m]  (2Rs x 2Rs)
hmin = 100; hmax = 200;    % Altitude band [m]

% PPP parameters
dmin = 30;                  % Minimum separation [m]  (safety zone)
vmin_uav = 10;              % Min per-UAV speed [m/s]
K_desired = 6;              % Desired number of neighbor UAVs to place

fprintf('============================================================\n');
fprintf('  OTFS-ISAC SYSTEM PARAMETERS  (ISAC_Parameters_Proposal_1)\n');
fprintf('============================================================\n');
fprintf('fc = %.0f GHz   B = %.2f MHz   df = %.0f kHz\n', fc/1e9, B/1e6, deltaF/1e3);
fprintf('M  = %d          N = %d\n', M, N);
fprintf('Tf = %.3f ms\n', Tf*1e3);
fprintf('delta_R = %.2f m   delta_v = %.2f m/s\n', delta_R, delta_v);
fprintf('DD grid covers: R in [0, %.1f m]  v in [%.1f, %.1f] m/s\n', ...
    R_grid_max, -v_grid_max, v_grid_max);
fprintf('Sensing radius Rs = %d m  =>  max delay bin l_max = %d / %d\n', Rs, l_Rs_max, M-1);
fprintf('vrel_max = %.0f m/s  =>  max Doppler bin k_max = +/-%d / %d\n', vrel_max, k_vrel_max, N/2);
fprintf('SNR = %d dB   CP = %d samples\n', SNR_dB, CP_length);
fprintf('============================================================\n\n');

%% =====================================================================
%  SECTION 2: UAV TOOLBOX — SCENARIO AND PLATFORM SETUP
%  =====================================================================
%  uavScenario requires UAV Toolbox (Aerospace / UAV System Toolbox).
%  Each UAV is a uavPlatform with an initial 3D pose (position + heading).
%  Velocities are stored in the platform's MotionInput or separately here.

fprintf('Setting up UAV Toolbox scenario...\n');

scene = uavScenario('UpdateRate', 1/Tf, 'StopTime', Tf*10);

% --- Ego UAV (UAV 1) at origin of local frame ---
pos_ego  = [0, 0, (hmin+hmax)/2];   % [x, y, z] in meters
vel_ego  = [vmax_uav, 0, 0];        % cruising along +x axis
egoUAV   = uavPlatform('UAV1', scene, 'ReferenceFrame', 'NED', ...
               'InitialPosition', pos_ego, ...
               'InitialVelocity', vel_ego);

fprintf('  UAV1 (ego): pos=[%.0f, %.0f, %.0f] m   vel=[%.0f, %.0f, %.0f] m/s\n', ...
    pos_ego(1), pos_ego(2), pos_ego(3), vel_ego(1), vel_ego(2), vel_ego(3));

%% =====================================================================
%  SECTION 3: STOCHASTIC UAV PLACEMENT (PPP in 3D volume)
%  =====================================================================
%  Neighbor UAVs are sampled uniformly in the 3D volume defined by
%  the horizontal sensing disc of radius Rs and altitude band [hmin, hmax].
%  A minimum separation dmin is enforced between all UAVs (hard-core PPP).
%  Speeds drawn Uniform[vmin, vmax]; 3D heading drawn uniformly on sphere.

fprintf('\nPlacing neighbor UAVs via PPP (Rs=%.0f m, dmin=%.0f m)...\n', Rs, dmin);

accepted_pos = [];   % [K x 3] accepted neighbor positions
accepted_vel = [];   % [K x 3] accepted neighbor velocity vectors

max_attempts = 2000;
n_attempts   = 0;
n_accepted   = 0;

while n_accepted < K_desired && n_attempts < max_attempts
    n_attempts = n_attempts + 1;

    % Uniform sample in disc of radius Rs (rejection sampling)
    r_try = Rs * sqrt(rand());
    theta_try = 2*pi*rand();
    x_try = r_try * cos(theta_try);
    y_try = r_try * sin(theta_try);
    z_try = hmin + (hmax-hmin)*rand();

    pos_try = [x_try, y_try, z_try];

    % Enforce minimum separation from ego and all accepted neighbors
    d_ego = norm(pos_try - pos_ego);
    if d_ego < dmin, continue; end

    too_close = false;
    for jj = 1:n_accepted
        if norm(pos_try - accepted_pos(jj,:)) < dmin
            too_close = true;
            break;
        end
    end
    if too_close, continue; end

    % Random 3D velocity: speed ~ Uniform[vmin, vmax], direction ~ Uniform on sphere
    spd    = vmin_uav + (vmax_uav - vmin_uav)*rand();
    az     = 2*pi*rand();
    el     = (rand() - 0.5) * pi/6;   % gentle elevation angle (UAVs mostly level)
    vx_try = spd * cos(el) * cos(az);
    vy_try = spd * cos(el) * sin(az);
    vz_try = spd * sin(el);

    n_accepted = n_accepted + 1;
    accepted_pos(n_accepted, :) = pos_try;   %#ok<AGROW>
    accepted_vel(n_accepted, :) = [vx_try, vy_try, vz_try]; %#ok<AGROW>
end

num_neighbors = n_accepted;
if num_neighbors < K_desired
    warning('Only %d/%d UAVs placed after %d attempts.', num_neighbors, K_desired, max_attempts);
end

%% =====================================================================
%  SECTION 4: REGISTER NEIGHBOR UAVS IN TOOLBOX + COMPUTE R, vr
%  =====================================================================

platform_names = cell(num_neighbors,1);
ranges_m       = zeros(1, num_neighbors);
radial_v_ms    = zeros(1, num_neighbors);

fprintf('\n%-6s %8s %8s %8s | %8s %8s %8s | %8s %8s\n', ...
    'UAV', 'x[m]', 'y[m]', 'z[m]', 'vx', 'vy', 'vz', 'R[m]', 'vr[m/s]');
fprintf(repmat('-',1,82)); fprintf('\n');

for j = 1:num_neighbors
    pname = sprintf('UAV%d', j+1);
    platform_names{j} = pname;

    uavPlatform(pname, scene, 'ReferenceFrame', 'NED', ...
        'InitialPosition', accepted_pos(j,:), ...
        'InitialVelocity', accepted_vel(j,:));

    % --- Geometry from UAV Toolbox state ---
    % Range: Euclidean distance from ego
    diff_pos = accepted_pos(j,:) - pos_ego;
    R_j      = norm(diff_pos);

    % Radial velocity: projection of relative velocity onto LOS unit vector
    u_hat    = diff_pos / R_j;                       % LOS unit vector
    rel_vel  = accepted_vel(j,:) - vel_ego;          % relative velocity vector
    vr_j     = dot(rel_vel, u_hat);                  % radial component

    % Clamp to unambiguous Doppler range (physical limit of this DD grid)
    vr_j_plot = max(-v_grid_max, min(v_grid_max, vr_j));

    ranges_m(j)    = R_j;
    radial_v_ms(j) = vr_j;    % true physics (may exceed vrel_max if geometry is unlucky)

    fprintf('UAV%-2d %8.1f %8.1f %8.1f | %8.2f %8.2f %8.2f | %8.1f %8.2f\n', ...
        j+1, accepted_pos(j,1), accepted_pos(j,2), accepted_pos(j,3), ...
        accepted_vel(j,1), accepted_vel(j,2), accepted_vel(j,3), R_j, vr_j);
end
fprintf('\n');

%% =====================================================================
%  SECTION 5: COMPUTE DD BIN INDICES + CHANNEL GAINS
%  =====================================================================

delays_s    = 2 * ranges_m    / c;
dopplers_Hz = 2 * radial_v_ms * fc / c;

delayResolution   = 1 / (M * deltaF);   % = delta_tau
dopplerResolution = 1 / (N * T);        % = delta_nu

l_bins = round(delays_s    / delayResolution);
k_bins = round(dopplers_Hz / dopplerResolution);

% Wrap k_bins to [-N/2, N/2-1] (Doppler periodicity)
k_bins = mod(k_bins + N/2, N) - N/2;

% Channel gains: radar equation 1/R^2 with random phase
alpha = (1 ./ ranges_m.^2) .* exp(1j * 2*pi*rand(1, num_neighbors));
alpha = alpha / max(abs(alpha));

fprintf('DD bin assignments:\n');
fprintf('%-6s %7s %7s | %9s %10s | %9s %10s\n', ...
    'UAV', 'l_bin', 'k_bin', 'R_est[m]', 'v_est[m/s]', 'R_true[m]', 'v_true[m/s]');
fprintf(repmat('-',1,70)); fprintf('\n');
for j = 1:num_neighbors
    R_est = l_bins(j) * delta_R;
    v_est = k_bins(j) * delta_v;
    fprintf('UAV%-2d %7d %7d | %9.1f %10.2f | %9.1f %10.2f\n', ...
        j+1, l_bins(j), k_bins(j), R_est, v_est, ranges_m(j), radial_v_ms(j));
end
fprintf('\n');

%% =====================================================================
%  SECTION 6: BUILD TIME-VARIANT CIR
%  =====================================================================

lenTotal    = numFrames * N * (M + CP_length);
z_phasor    = exp(1j * 2*pi / (N * M));
maxDelayTap = max(l_bins);
numTaps_DTB = maxDelayTap + 1;

fprintf('Building CIR: %d taps x %d samples (%.1f MB)...\n', ...
    numTaps_DTB, lenTotal, numTaps_DTB*lenTotal*16/1e6);

CIR = zeros(numTaps_DTB, lenTotal);
for indTime = 0 : lenTotal-1
    for j = 1 : num_neighbors
        if l_bins(j) >= 0   % only causal taps
            CIR(l_bins(j)+1, indTime+1) = CIR(l_bins(j)+1, indTime+1) ...
                + alpha(j) * z_phasor^( k_bins(j) * (indTime - l_bins(j)) );
        end
    end
end
fprintf('  Done.\n\n');

%% =====================================================================
%  SECTION 7: TX — PILOT IMPULSE IN DD DOMAIN
%  =====================================================================

X_DD = zeros(M, N);
l_pilot = 1;   % delay bin 0 (1-indexed)
k_pilot = 1;   % Doppler bin 0 (1-indexed)
X_DD(l_pilot, k_pilot) = 1;

fprintf('TX: Pilot impulse at DD (l=%d, k=%d)\n\n', l_pilot-1, k_pilot-1);

%% =====================================================================
%  SECTION 8: OTFS MODULATION (ISFFT + Heisenberg)
%  =====================================================================

F_M = dftmtx(M) / sqrt(M);   % Unitary DFT, freq dimension
F_N = dftmtx(N) / sqrt(N);   % Unitary DFT, time dimension

% ISFFT: DD -> TF
X_TF = F_M * X_DD * F_N';

% Heisenberg: TF -> delay-time
X_delayTime = F_M' * X_TF;

%% =====================================================================
%  SECTION 9: CHANNEL — PER-SYMBOL CIRCULAR CONVOLUTION
%  =====================================================================

Y_delayTime = zeros(M, N);

for n = 1:N
    indTime_c = (n-1)*(M + CP_length) + CP_length + round(M/2);
    indTime_c = min(indTime_c, lenTotal);

    h_n = zeros(M, 1);
    for i = 1:numTaps_DTB
        h_n(i) = CIR(i, indTime_c);
    end

    x_n = X_delayTime(:, n);
    Y_delayTime(:, n) = ifft( fft(x_n, M) .* fft(h_n, M) );
end

% AWGN
sig_pwr  = mean(abs(Y_delayTime(:)).^2);
NoiseVar = sig_pwr / (10^(SNR_dB/10));
Y_delayTime = Y_delayTime + sqrt(NoiseVar/2)*(randn(M,N)+1j*randn(M,N));

fprintf('Channel: per-symbol circular conv + AWGN at %d dB SNR.\n\n', SNR_dB);

%% =====================================================================
%  SECTION 10: OTFS DEMODULATION (Wigner + SFFT)
%  =====================================================================

Y_TF = F_M * Y_delayTime;        % Wigner
Y_DD = F_M' * Y_TF * F_N;        % SFFT

h_mag = abs(Y_DD);

%% =====================================================================
%  SECTION 11: PEAK DETECTION
%  =====================================================================

noise_floor = median(h_mag(:));
threshold   = noise_floor * 5;

fprintf('PEAK DETECTION  (threshold = 5 x noise floor = %.3e)\n', threshold);
fprintf('%-6s | %5s %5s | %9s %10s | %9s %10s | %10s | %s\n', ...
    'UAV', 'l', 'k', 'R_est[m]', 'v_est[m/s]', 'R_true[m]', 'v_true[m/s]', '|h|', 'Status');
fprintf(repmat('-',1,90)); fprintf('\n');

detected = false(1, num_neighbors);
for j = 1:num_neighbors
    l_out = mod((l_pilot-1) + l_bins(j), M) + 1;
    k_out = mod((k_pilot-1) + k_bins(j), N) + 1;

    peak_val = h_mag(l_out, k_out);
    R_est    = l_bins(j) * delta_R;
    v_est    = k_bins(j) * delta_v;

    detected(j) = peak_val > threshold;
    status = 'DETECTED';
    if ~detected(j), status = 'MISSED'; end

    fprintf('UAV%-2d | %5d %5d | %9.1f %10.2f | %9.1f %10.2f | %10.4e | %s\n', ...
        j+1, l_bins(j), k_bins(j), R_est, v_est, ranges_m(j), radial_v_ms(j), peak_val, status);
end
fprintf('\nDetection rate: %d / %d\n\n', sum(detected), num_neighbors);

%% =====================================================================
%  SECTION 12: VISUALIZATION
%  =====================================================================
%  Plot 1: FULL DD heatmap with Rs and vrel_max boundaries overlaid
%  Plot 2: UAV 3D positions in the airspace (UAV Toolbox view)
%  Plot 3: Zoomed 3D bar plot around peaks

% --- Signed Doppler indices and output bin positions ---
l_indices = mod((l_pilot-1) + l_bins, M) + 1;
k_indices = mod((k_pilot-1) + k_bins, N) + 1;
k_signed  = k_bins;   % already wrapped to [-N/2, N/2-1]

% --- Full DD grid axes ---
range_axis_full    = (0:M-1) * delta_R;              % 0 to 2499 m
velocity_axis_full = (-N/2 : N/2-1) * delta_v;      % -187 to +187 m/s

% Rearrange Y_DD columns to signed Doppler order
k_order  = mod((0:N-1) - N/2, N) + 1;   % indices to shift zero to center
h_full   = h_mag(:, k_order);           % M x N, Doppler-centered

% ---- Figure 1: Full DD heatmap ----------------------------------------
fig1 = figure('Color','w','Position',[50 80 1100 650]);
imagesc(velocity_axis_full, range_axis_full, h_full);
ax1 = gca;
set(ax1, 'YDir','normal', 'FontSize',11, 'XColor','k','YColor','k','Color','w');

colormap(jet);
cb = colorbar;
ylabel(cb, '|h(\tau,\nu)|', 'FontSize',12, 'Color','k');
cb.Color = 'k';

hold on;

% Sensing radius boundary (horizontal line on range axis)
yline(Rs, 'w--', 'LineWidth', 1.8, ...
    'Label', sprintf('Rs = %d m', Rs), ...
    'LabelHorizontalAlignment','right', ...
    'FontSize',10);

% vrel_max boundaries (vertical lines on velocity axis)
xline(vrel_max, 'w--', 'LineWidth', 1.8, ...
    'Label', sprintf('+v_{rel,max}=%.0f m/s', vrel_max), ...
    'LabelVerticalAlignment','bottom', ...
    'FontSize',10);

xline(-vrel_max, 'w--', 'LineWidth', 1.8, ...
    'Label', sprintf('-v_{rel,max}=%.0f m/s', vrel_max), ...
    'LabelVerticalAlignment','bottom', ...
    'FontSize',10);

colors_m = lines(num_neighbors);

% Store text for side annotation box
legend_lines = {};
det_count = 0;

for j = 1:num_neighbors
    v_j = k_signed(j) * delta_v;
    r_j = (l_indices(j)-1) * delta_R;
    peak_h = h_mag(l_indices(j), k_indices(j));

    if peak_h > threshold
        det_count = det_count + 1;

        % Peak marker
        plot(v_j, r_j, 'wo', 'MarkerSize',16, 'LineWidth',2.5);
        plot(v_j, r_j, 'o', 'MarkerSize',16, 'LineWidth',1.8, 'Color',colors_m(j,:));

        % Small index label only
        text(v_j + 1.5*delta_v, r_j + 1.5*delta_R, sprintf('%d', j+1), ...
            'FontSize',9.5, ...
            'FontWeight','bold', ...
            'Color','w', ...
            'BackgroundColor','k', ...
            'Margin',1, ...
            'HorizontalAlignment','center');

        % Save mapping line for annotation box
        legend_lines{end+1} = sprintf('%d: UAV%d  (%.0f m, %.1f m/s)', ...
            j+1, j+1, ranges_m(j), radial_v_ms(j));
    end
end

hold off;

xlim([-v_grid_max v_grid_max]);
ylim([0 R_grid_max]);

xlabel('Radial Velocity [m/s]', 'FontSize',13, 'FontWeight','bold', 'Color','k');
ylabel('Range [m]',             'FontSize',13, 'FontWeight','bold', 'Color','k');
title('OTFS-ISAC: Full Delay-Doppler Grid (PPP Neighbors, UAV Toolbox)', ...
    'FontSize',14, 'FontWeight','bold', 'Color','k');

grid on;
box on;

% ---- Add compact mapping box ------------------------------------------
if ~isempty(legend_lines)
    annotation_text = strjoin(legend_lines, '\n');

    annotation(fig1, 'textbox', [0.77 0.18 0.20 0.30], ...
        'String', annotation_text, ...
        'FitBoxToText', 'on', ...
        'BackgroundColor', 'w', ...
        'EdgeColor', 'k', ...
        'LineWidth', 1.0, ...
        'FontSize', 9, ...
        'FontWeight', 'bold', ...
        'Interpreter', 'none');
end

% ---- Optional: print mapping in command window ------------------------
fprintf('\nDetected UAV peaks:\n');
fprintf('---------------------------------------------\n');
fprintf('Idx\tUAV\tRange (m)\tRadial Velocity (m/s)\n');
fprintf('---------------------------------------------\n');

for j = 1:num_neighbors
    v_j = k_signed(j) * delta_v;
    r_j = (l_indices(j)-1) * delta_R;
    peak_h = h_mag(l_indices(j), k_indices(j));

    if peak_h > threshold
        fprintf('%d\tUAV%d\t%.0f\t\t%.1f\n', ...
            j+1, j+1, ranges_m(j), radial_v_ms(j));
    end
end
fprintf('---------------------------------------------\n');

exportgraphics(fig1, 'dd_heatmap_fullgrid.png', ...
    'Resolution',300, 'BackgroundColor','white');
fprintf('Saved: dd_heatmap_fullgrid.png\n');

% ---- Figure 2: 3D Airspace — UAV positions ----------------------------
fig2 = figure('Color','w','Position',[100 100 900 700]);
ax2  = axes('Parent',fig2);ax2.FontSize = 11;

% Draw sensing sphere (wireframe circle at ego altitude)
theta_c = linspace(0,2*pi,200);
plot3(Rs*cos(theta_c), Rs*sin(theta_c), ...
    pos_ego(3)*ones(size(theta_c)), 'b--', 'LineWidth',1.5);
hold on;

% Ego UAV
scatter3(pos_ego(1), pos_ego(2), pos_ego(3), 200, 'r', 'filled', 'Marker','^');
text(pos_ego(1)+10, pos_ego(2)+10, pos_ego(3)+5, 'UAV1 (ego)', ...
    'FontSize',10,'FontWeight','bold','Color','r');

% Draw velocity arrow for ego
quiver3(pos_ego(1),pos_ego(2),pos_ego(3), ...
    vel_ego(1)*3,vel_ego(2)*3,vel_ego(3)*3, 0, 'r','LineWidth',1.5);

for j = 1:num_neighbors
    clr = colors_m(j,:);
    scatter3(accepted_pos(j,1),accepted_pos(j,2),accepted_pos(j,3), ...
        120, clr, 'filled', 'Marker','o');
    text(accepted_pos(j,1)+8, accepted_pos(j,2)+8, accepted_pos(j,3)+3, ...
        sprintf('UAV%d\nR=%.0fm\nvr=%.1fm/s',j+1,ranges_m(j),radial_v_ms(j)), ...
        'FontSize',8,'Color',clr,'FontWeight','bold');
    % Velocity arrow
    quiver3(accepted_pos(j,1),accepted_pos(j,2),accepted_pos(j,3), ...
        accepted_vel(j,1)*3,accepted_vel(j,2)*3,accepted_vel(j,3)*3, ...
        0, 'Color',clr,'LineWidth',1.2);
    % LOS line to ego
    plot3([pos_ego(1) accepted_pos(j,1)],[pos_ego(2) accepted_pos(j,2)], ...
          [pos_ego(3) accepted_pos(j,3)], '--','Color',[clr 0.35],'LineWidth',0.8);
end

% Altitude band
patch(Rs*[-1 1 1 -1],Rs*[-1 -1 1 1],hmin*ones(1,4), ...
    'b','FaceAlpha',0.05,'EdgeColor','b','LineStyle',':');
patch(Rs*[-1 1 1 -1],Rs*[-1 -1 1 1],hmax*ones(1,4), ...
    'b','FaceAlpha',0.05,'EdgeColor','b','LineStyle',':');
ax2.Color        = 'w';          % axes panel background white
ax2.XColor       = 'k';          % X axis line, ticks, tick labels → black
ax2.YColor       = 'k';          % Y axis line, ticks, tick labels → black
ax2.ZColor       = 'k';          % Z axis line, ticks, tick labels → black
ax2.GridColor    = [0.4 0.4 0.4];% grid lines mid-grey (visible on white)
ax2.GridAlpha    = 0.3;
ax2.MinorGridColor = [0.6 0.6 0.6];
ax2.FontSize     = 12;           % tick label font size
ax2.FontWeight   = 'normal';
ax2.LineWidth    = 0.8;

hold off;
xlabel('X [m]','FontSize',12, 'Color','k'); ylabel('Y [m]','FontSize',12, 'Color','k'); zlabel('Altitude [m]','FontSize',12, 'Color','k');
title(sprintf('3D UAV Positions (PPP, Rs=%.0f m)  — %d neighbors', Rs, num_neighbors), ...
    'FontSize',13,'FontWeight','bold', 'Color','k');
legend('Sensing boundary','Ego UAV','Location','northeast');
lg.TextColor = 'k';
lg.EdgeColor = [0.4 0.4 0.4];
lg.Color     = 'w';
grid on; box on; view(35,25);
ax2.FontSize = 11;

exportgraphics(fig2,'uav_3d_positions.png','Resolution',300,'BackgroundColor','white');
fprintf('Saved: uav_3d_positions.png\n');

% ---- Figure 3: Zoomed 3D bar plot around detected peaks ---------------
l_det = l_indices(detected);
k_det = k_indices(detected);

if any(detected)
    l_margin = 6; k_margin = 6;
    l_lo = max(1, min(l_det) - l_margin);
    l_hi = min(M, max(l_det) + l_margin);

    k_s_lo = min(k_signed(detected)) - k_margin;
    k_s_hi = max(k_signed(detected)) + k_margin;
    k_s_range  = k_s_lo : k_s_hi;
    k_g_range  = mod(k_s_range, N) + 1;

    h_plot = h_mag(l_lo:l_hi, k_g_range);
    r_axis = ((l_lo:l_hi)-1) * delta_R;
    v_axis = k_s_range * delta_v;

    fig3 = figure('Color','w','Position',[150 50 1100 750]);
    b = bar3(h_plot, 1);
    colormap(jet);
    for kk = 1:length(b)
        zd = b(kk).ZData; b(kk).CData = zd;
        b(kk).FaceColor = 'interp'; b(kk).EdgeColor = 'none';
    end
    ax3 = gca;
    ax3.FontSize=11; ax3.XColor='k'; ax3.YColor='k'; ax3.ZColor='k';
    ax3.GridColor='k'; ax3.GridAlpha=0.18; ax3.Projection='perspective'; ax3.Color='w';

    ytv = 1:max(1,round(size(h_plot,1)/6)):size(h_plot,1);
    ax3.YTick = ytv;
    ax3.YTickLabel = arrayfun(@(i) sprintf('%.0f',r_axis(i)), ytv,'UniformOutput',false);
    xtv = 1:max(1,round(size(h_plot,2)/8)):size(h_plot,2);
    ax3.XTick = xtv;
    ax3.XTickLabel = arrayfun(@(i) sprintf('%.1f',v_axis(i)), xtv,'UniformOutput',false);

    xlabel('Radial Velocity [m/s]','FontSize',13,'FontWeight','bold','Color','k');
    ylabel('Range [m]',            'FontSize',13,'FontWeight','bold','Color','k');
    zlabel('|h(\tau,\nu)|',        'FontSize',12,'Color','k');
    title('OTFS-ISAC: DD Response — Zoomed Around Detections (3D)', ...
        'FontSize',14,'FontWeight','bold','Color','k');
    zlim([0, max(h_plot(:))*1.15]); grid on; box on; view(-50,25);

    hold on;
    j_det_idx = find(detected);
    for jj = 1:length(j_det_idx)
        j  = j_det_idx(jj);
        li = l_indices(j) - l_lo + 1;
        ki = find(k_s_range == k_signed(j),1);
        if ~isempty(ki)
            text(ki, li, h_mag(l_indices(j),k_indices(j)) + max(h_plot(:))*0.07, ...
                sprintf('UAV%d\n(%.0fm,%.1fm/s)',j+1,ranges_m(j),radial_v_ms(j)), ...
                'FontSize',8.5,'FontWeight','bold','HorizontalAlignment','center','Color','r');
        end
    end
    hold off;

    exportgraphics(fig3,'dd_bar3d_zoomed.png','Resolution',300,'BackgroundColor','white');
    fprintf('Saved: dd_bar3d_zoomed.png\n');
else
    fprintf('No detections — skipping zoomed bar plot.\n');
end

fprintf('\nDone.\n');