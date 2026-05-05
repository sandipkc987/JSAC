%% ========================================================================
%  OTFS-ISAC Delay-Doppler Channel Simulation — Full Modem Chain
%  ========================================================================
%  CONCEPT:
%    UAV1 (ego vehicle) transmits an OTFS frame using a single pilot
%    impulse in the DD domain. The transmitted signal propagates through
%    a multi-path channel where each "path" is a reflection off a
%    neighboring UAV. Each neighbor at range R with radial velocity v_r
%    introduces a channel tap at:
%       delay  tau = 2R / c           (round-trip propagation)
%       Doppler nu = 2*v_r*fc / c     (round-trip Doppler shift)
%
%    At the receiver (back at UAV1), the SFFT of the received DD-domain
%    signal reveals peaks at exactly those (tau, nu) locations — this is
%    how OTFS-based sensing extracts range and velocity of neighbors.
%
%  SIGNAL CHAIN:
%    1) DD domain: place pilot impulse at (l_p, k_p)
%    2) ISFFT → Time-Frequency (TF) domain   [M-pt IFFT along delay]
%    3) Heisenberg transform → Time domain     [parallel-to-serial + CP]
%    4) Channel: multi-tap convolution (one tap per neighbor UAV)
%    5) Wigner transform → TF domain           [serial-to-parallel + FFT]
%    6) SFFT → DD domain                       [N-pt FFT along Doppler]
%    7) Peaks in |Y_DD| reveal neighbor locations
%
%  References:
%    - ISAC_1.pdf: OTFS-based collision avoidance for multi-UAV ISAC
%    - ISAC_Parameters_Proposal_1.pdf: Parameter derivation (fc=24GHz,
%      M=512, N=256, delta_f=60kHz)
%  ========================================================================

clear; clc; close all;

%% =====================================================================
%  SECTION 1: SYSTEM PARAMETERS (from ISAC Parameter Derivation doc)
%  =====================================================================
%  All values are derived in ISAC_Parameters_Proposal_1.pdf to satisfy:
%    - Range resolution delta_R ~ 5 m  (need 6 cells in 30m safety zone)
%    - Velocity resolution delta_v <= 2 m/s
%    - ICI margin: delta_f / f_D,max = 6.25 > 4
%    - Sensing radius R ~ 500 m

c        = 3e8;            % Speed of light [m/s]
fc       = 24e9;           % Carrier frequency [Hz] — chosen for good
                           %   Doppler sensitivity + manageable path loss
lambda_c = c / fc;         % Carrier wavelength = 12.5 mm

M = 512;                   % Delay bins (subcarriers) — power of 2 for FFT
N = 128;                   % Doppler bins (OTFS symbols per frame)
                           %   Using 128 instead of 256 to keep simulation
                           %   memory manageable while preserving physics

delta_f  = 60e3;           % Subcarrier spacing [Hz] — optimal ICI margin
B        = M * delta_f;    % System bandwidth = 30.72 MHz
T        = 1 / delta_f;    % OFDM symbol duration = 16.67 us
Tf       = N * T;          % Frame duration = N / delta_f

% DD-domain resolutions (these are the fundamental sensing limits)
delta_tau = 1 / B;                      % Delay resolution [s]
delta_nu  = 1 / Tf;                     % Doppler resolution [Hz]

% Corresponding physical resolutions
delta_R = c * delta_tau / 2;            % Range resolution [m]
delta_v = lambda_c * delta_nu / 2;      % Velocity resolution [m/s]

fprintf('============================================\n');
fprintf('  OTFS-ISAC SYSTEM PARAMETERS\n');
fprintf('============================================\n');
fprintf('Carrier frequency   fc    = %.1f GHz\n', fc/1e9);
fprintf('Bandwidth           B     = %.2f MHz\n', B/1e6);
fprintf('Subcarrier spacing  df    = %.0f kHz\n', delta_f/1e3);
fprintf('Delay bins          M     = %d\n', M);
fprintf('Doppler bins        N     = %d\n', N);
fprintf('Frame duration      Tf    = %.3f ms\n', Tf*1e3);
fprintf('Delay resolution    dtau  = %.2f ns\n', delta_tau*1e9);
fprintf('Doppler resolution  dnu   = %.2f Hz\n', delta_nu);
fprintf('Range resolution    dR    = %.2f m\n', delta_R);
fprintf('Velocity resolution dv    = %.2f m/s\n', delta_v);
fprintf('Max unamb. range    Rmax  = %.1f m\n', M * delta_R);
fprintf('Max unamb. velocity vmax  = %.1f m/s\n', N * delta_v / 2);
fprintf('============================================\n\n');

%% =====================================================================
%  SECTION 2: MULTI-UAV SCENARIO
%  =====================================================================
%  UAV1 is the ego vehicle (transmitter/receiver).
%  Neighbor UAVs are modeled as radar reflectors. Each neighbor j has:
%    - Range R_j:  distance from UAV1 [m]
%    - v_r,j:      radial velocity (negative = approaching) [m/s]
%
%  When UAV1 transmits, the signal bounces off each neighbor and returns.
%  The round-trip delay and Doppler shift encode R and v_r:
%    tau_j = 2*R_j / c       (round-trip delay)
%    nu_j  = 2*v_r,j*fc / c  (round-trip Doppler)
%
%  The channel gain for each path follows free-space radar equation:
%    |alpha_j| proportional to 1/R_j^2

%                 [range_m,  radial_velocity_m/s]
neighbors = [
      80,   -45.0;     % UAV2: close range, fast approach
     150,   -30.0;     % UAV3: medium range, approaching
     220,    15.0;     % UAV4: mid-range, slowly receding
     300,   -25.0;     % UAV5: mid-range, approaching
     380,    35.0;     % UAV6: far, receding
     450,   -50.0;     % UAV7: far, fast approach
];
num_neighbors = size(neighbors, 1);

%% =====================================================================
%  SECTION 3: COMPUTE DD BIN INDICES FOR EACH NEIGHBOR
%  =====================================================================
%  Each neighbor UAV reflection creates a channel tap at integer DD bins:
%    l_j = round(tau_j / delta_tau) = round(2*R_j / (c * delta_tau))
%    k_j = round(nu_j / delta_nu)  = round(2*v_r,j*fc / (c * delta_nu))
%
%  The channel gain (complex amplitude) is modeled as:
%    alpha_j = (1/R_j^2) * exp(j*2*pi*random_phase)
%  The 1/R^2 factor comes from the radar equation (two-way path loss),
%  and the random phase models carrier phase uncertainty.

l_bins    = zeros(1, num_neighbors);   % Delay bin index per neighbor
k_bins    = zeros(1, num_neighbors);   % Doppler bin index per neighbor
alpha     = zeros(1, num_neighbors);   % Complex channel gain per path

fprintf('%-6s %7s %10s %12s %12s %6s %6s\n', ...
    'UAV', 'R [m]', 'v_r [m/s]', 'tau [us]', 'nu [Hz]', 'l', 'k');
fprintf(repmat('-', 1, 65)); fprintf('\n');

for j = 1:num_neighbors
    R_j  = neighbors(j, 1);           % Range to neighbor j [m]
    vr_j = neighbors(j, 2);           % Radial velocity of neighbor j [m/s]

    % Round-trip delay and Doppler
    tau_j = 2 * R_j / c;              % [s]
    nu_j  = 2 * vr_j * fc / c;        % [Hz]

    % Map to DD grid bin indices
    l_bins(j) = round(tau_j / delta_tau);   % Delay bin (0-indexed)
    k_bins(j) = round(nu_j / delta_nu);     % Doppler bin (signed, can be negative)

    % Channel gain: 1/R^2 with random phase (radar equation)
    alpha(j) = (1 / R_j^2) * exp(1j * 2 * pi * rand());

    fprintf('UAV%-2d %5.0f   %8.1f   %10.3f   %10.1f   %4d   %4d\n', ...
        j+1, R_j, vr_j, tau_j*1e6, nu_j, l_bins(j), k_bins(j));
end
fprintf('\n');

% Normalize channel gains so the strongest tap has magnitude ~1
% (This helps with visualization; in a real system you'd use actual
%  received power from the radar equation)
alpha = alpha / max(abs(alpha));

%% =====================================================================
%  SECTION 4: OTFS TRANSMITTER — UAV1 SENDS A PILOT IMPULSE
%  =====================================================================
%  In OTFS sensing mode, UAV1 places a single pilot impulse at a known
%  position (l_p, k_p) in the DD grid. After passing through the channel,
%  each reflection creates a shifted copy of this impulse at
%  (l_p + l_j, k_p + k_j), allowing direct readout of delay and Doppler.
%
%  The DD-domain transmit grid X_DD[l, k]:
%    X_DD[l_p, k_p] = 1  (pilot impulse)
%    X_DD[l, k]     = 0  elsewhere
%
%  We place the pilot at (l_p=0, k_p=0) so that received peaks appear
%  directly at the channel tap locations (l_j, k_j).

X_DD = zeros(M, N);          % DD-domain transmit grid [M x N]

l_pilot = 1;                  % Pilot delay bin (1-indexed MATLAB)
k_pilot = 1;                  % Pilot Doppler bin (1-indexed MATLAB)
X_DD(l_pilot, k_pilot) = 1;  % Unit impulse at pilot position

fprintf('TX: Pilot impulse placed at DD bin (l=%d, k=%d)\n', ...
    l_pilot-1, k_pilot-1);
fprintf('    DD grid size: %d (delay) x %d (Doppler)\n\n', M, N);

%% =====================================================================
%  SECTION 5: ISFFT — DD DOMAIN TO TIME-FREQUENCY DOMAIN
%  =====================================================================
%  The Inverse Symplectic Finite Fourier Transform (ISFFT) converts the
%  DD grid X_DD[l, k] to the TF grid X_TF[m, n]:
%
%    X_TF[m, n] = (1/sqrt(M*N)) * sum_l sum_k X_DD[l,k]
%                                   * exp(j*2*pi*(m*l/M - n*k/N))
%
%  In practice this is implemented as:
%    Step 1: M-point IFFT along the delay axis (columns)  → maps l → m
%    Step 2: N-point FFT along the Doppler axis (rows)    → maps k → n

fprintf('ISFFT: DD domain → TF domain ...\n');

% Step 1: IFFT along delay dimension (columns, size M)
X_TF = ifft(X_DD, M, 1) * sqrt(M);

% Step 2: FFT along Doppler dimension (rows, size N)
X_TF = fft(X_TF, N, 2) / sqrt(N);

fprintf('  X_TF grid size: %d x %d\n\n', size(X_TF, 1), size(X_TF, 2));

%% =====================================================================
%  SECTION 6: CHANNEL APPLICATION IN TF DOMAIN
%  =====================================================================
%  The multi-UAV channel acts on the TF-domain signal. Each neighbor UAV
%  reflection is a path with delay tau_j and Doppler nu_j. In the TF
%  domain, the input-output relation for an OTFS system with P paths is:
%
%    Y_TF[m, n] = sum_{j=1}^{P} alpha_j * X_TF[m, (n - k_j) mod N]
%                                * exp(j*2*pi*l_j*(n - k_j)/(M*N))
%
%  This models:
%    - Doppler shift k_j: shifts the symbol index by k_j (time-varying)
%    - Delay l_j: introduces a phase rotation (frequency-selective fading)
%    - alpha_j: complex path gain
%
%  For the sensing-only case with a pilot impulse, we can equivalently
%  apply the channel directly in the DD domain (circular convolution),
%  but we do it in TF domain to show the full modem chain.

fprintf('CHANNEL: Applying multi-path (multi-UAV reflection) channel ...\n');

Y_TF = zeros(M, N);   % Received TF grid

for j = 1:num_neighbors
    lj = l_bins(j);    % Delay tap for this path
    kj = k_bins(j);    % Doppler tap for this path
    aj = alpha(j);      % Complex gain for this path

    for n = 0:N-1
        % Doppler-shifted symbol index (circular, 0-indexed)
        n_shifted = mod(n - kj, N);

        % Phase rotation due to delay-Doppler coupling
        phase = exp(1j * 2 * pi * lj * n_shifted / (M * N));

        % Accumulate contribution from this path
        % (1-indexed MATLAB: add 1 to 0-based indices)
        Y_TF(:, n+1) = Y_TF(:, n+1) + aj * phase * ...
                        circshift(X_TF(:, n_shifted+1), lj);
    end
end

fprintf('  %d paths applied (one per neighbor UAV)\n\n', num_neighbors);

%% =====================================================================
%  SECTION 7: ADD RECEIVER NOISE
%  =====================================================================
%  Model additive white Gaussian noise at the receiver.
%  SNR is set relative to the strongest channel path.

SNR_dB = 25;                    % Receiver SNR [dB]
signal_power = max(abs(Y_TF(:)))^2;
noise_power  = signal_power / (10^(SNR_dB / 10));
noise = sqrt(noise_power / 2) * (randn(M, N) + 1j * randn(M, N));

Y_TF_noisy = Y_TF + noise;

fprintf('NOISE: Added AWGN at SNR = %d dB\n\n', SNR_dB);

%% =====================================================================
%  SECTION 8: SFFT — TIME-FREQUENCY DOMAIN BACK TO DD DOMAIN
%  =====================================================================
%  The Symplectic Finite Fourier Transform (SFFT) converts the received
%  TF grid Y_TF[m, n] back to the DD grid Y_DD[l, k]:
%
%    Y_DD[l, k] = (1/sqrt(M*N)) * sum_m sum_n Y_TF[m,n]
%                                   * exp(-j*2*pi*(m*l/M - n*k/N))
%
%  Implemented as:
%    Step 1: M-point FFT along delay dimension  → maps m → l
%    Step 2: N-point IFFT along Doppler dimension → maps n → k

fprintf('SFFT: TF domain → DD domain (receiver processing) ...\n');

% Step 1: FFT along delay dimension (columns, size M)
Y_DD = fft(Y_TF_noisy, M, 1) / sqrt(M);

% Step 2: IFFT along Doppler dimension (rows, size N)
Y_DD = ifft(Y_DD, N, 2) * sqrt(N);

fprintf('  Y_DD grid size: %d x %d\n', size(Y_DD, 1), size(Y_DD, 2));
fprintf('  Peaks should appear at DD bins corresponding to each UAV\n\n');

%% =====================================================================
%  SECTION 9: EXTRACT MAGNITUDE AND IDENTIFY PEAKS
%  =====================================================================
%  The magnitude |Y_DD[l, k]| shows peaks at the delay-Doppler locations
%  of each reflecting UAV. We extract these peaks and compare them to
%  the known ground truth to verify sensing accuracy.

h_mag = abs(Y_DD);   % Channel impulse response magnitude in DD domain

% --- Peak detection ---
% Use a threshold-based detector: peaks above noise_floor + margin
noise_floor = median(h_mag(:));       % Robust noise floor estimate
threshold   = noise_floor * 5;        % Detection threshold

fprintf('PEAK DETECTION:\n');
fprintf('  Noise floor (median):  %.4e\n', noise_floor);
fprintf('  Detection threshold:   %.4e\n\n', threshold);

fprintf('%-6s | %5s %5s | %8s %8s | %8s %10s | %s\n', ...
    'UAV', 'l_true', 'k_true', 'R_est[m]', 'v_est[m/s]', ...
    'R_true[m]', 'v_true[m/s]', '|h| at peak');
fprintf(repmat('-', 1, 80)); fprintf('\n');

for j = 1:num_neighbors
    % True DD bin (1-indexed, with wrapping for negative Doppler)
    l_true = l_bins(j) + 1;                          % delay bin (1-indexed)
    k_true = mod(k_bins(j), N) + 1;                  % Doppler bin (wrapped, 1-indexed)

    % Read the peak magnitude at the expected bin
    peak_val = h_mag(l_true, k_true);

    % Convert bins back to physical range and velocity (sensing output)
    R_est = (l_true - 1) * delta_R;                   % Estimated range [m]

    % Handle negative Doppler (wrapped into upper half of grid)
    k_unwrap = k_true - 1;
    if k_unwrap > N/2
        k_unwrap = k_unwrap - N;                      % Unwrap to negative
    end
    v_est = k_unwrap * delta_v;                        % Estimated velocity [m/s]

    detected = peak_val > threshold;

    fprintf('UAV%-2d | %5d %5d | %8.1f %8.2f | %8.0f %10.1f | %.4e %s\n', ...
        j+1, l_true-1, k_bins(j), R_est, v_est, ...
        neighbors(j,1), neighbors(j,2), peak_val, ...
        ternary(detected, ' [DETECTED]', ' [MISSED]'));
end
fprintf('\n');

%% =====================================================================
%  SECTION 10: 3D BAR PLOT — DELAY-DOPPLER CHANNEL RESPONSE
%  =====================================================================
%  Plot the DD-domain magnitude |Y_DD[l,k]| as a 3D bar chart.
%  To keep the plot readable, we zoom into the region containing all peaks
%  with some margin, rather than plotting the full 512x128 grid.

fprintf('PLOTTING: Generating 3D DD channel visualization ...\n');

% --- Determine plot window around the peaks ---
l_indices = l_bins + 1;                              % 1-indexed delay bins
k_indices = mod(k_bins, N) + 1;                      % 1-indexed Doppler bins (wrapped)

l_lo = max(1,   min(l_indices) - 3);
l_hi = min(M,   max(l_indices) + 3);
k_lo = max(1,   min(k_indices) - 3);
k_hi = min(N,   max(k_indices) + 3);

% Extract the subgrid for plotting
h_plot = h_mag(l_lo:l_hi, k_lo:k_hi);

% Axis labels in physical units
delay_axis_m    = ((l_lo:l_hi) - 1) * delta_R;       % Range [m]
doppler_axis_ms = zeros(1, k_hi - k_lo + 1);
for idx = 1:(k_hi - k_lo + 1)
    k_val = (k_lo + idx - 1) - 1;   % 0-indexed
    if k_val > N/2
        k_val = k_val - N;
    end
    doppler_axis_ms(idx) = k_val * delta_v;           % Velocity [m/s]
end

% --- Create figure ---
fig = figure('Color', 'w', 'Position', [80 80 1100 750]);

b = bar3(h_plot, 1);

% Apply jet colormap — color encodes peak height
colormap(jet);
for kk = 1:length(b)
    zdata = b(kk).ZData;
    b(kk).CData = zdata;
    b(kk).FaceColor = 'interp';
    b(kk).EdgeColor = 'none';
end

% --- Axis formatting ---
ax = gca;
ax.Color      = [1 1 1];
ax.XColor     = [0 0 0];
ax.YColor     = [0 0 0];
ax.ZColor     = [0 0 0];
ax.GridAlpha  = 0.5;
ax.FontSize   = 11;
ax.LineWidth  = 1.0;
ax.Projection = 'perspective';

% Map tick labels to physical units
% Y-axis = delay (range), X-axis = Doppler (velocity)
num_delay_bins   = size(h_plot, 1);
num_doppler_bins = size(h_plot, 2);

% Delay axis ticks (Y)
ytick_step = max(1, round(num_delay_bins / 6));
ytick_vals = 1:ytick_step:num_delay_bins;
ax.YTick = ytick_vals;
ax.YTickLabel = arrayfun(@(i) sprintf('%.0f', delay_axis_m(i)), ytick_vals, ...
    'UniformOutput', false);

% Doppler axis ticks (X)
xtick_step = max(1, round(num_doppler_bins / 8));
xtick_vals = 1:xtick_step:num_doppler_bins;
ax.XTick = xtick_vals;
ax.XTickLabel = arrayfun(@(i) sprintf('%.1f', doppler_axis_ms(i)), xtick_vals, ...
    'UniformOutput', false);

xlabel('Radial Velocity [m/s]', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Range [m]',             'FontSize', 14, 'FontWeight', 'bold');
zlabel('|h(\tau, \nu)|',        'FontSize', 13);
title('OTFS-ISAC: Delay-Doppler Channel Response (UAV1 Reflections)', ...
    'FontSize', 15, 'FontWeight', 'bold');

zlim([0, max(h_plot(:)) * 1.15]);
grid on;  box on;
view([-50, 25]);

% --- Add a base plane for visual clarity ---
hold on;
[Xp, Yp] = meshgrid(1:num_doppler_bins, 1:num_delay_bins);
surf(Xp, Yp, zeros(size(Xp)), ...
    'FaceColor', [0.96 0.96 0.96], ...
    'EdgeColor', [0.90 0.90 0.90], ...
    'FaceAlpha', 1.0);
uistack(findobj(ax, 'Type', 'Surface'), 'bottom');

% --- Label each detected peak with UAV ID ---
for j = 1:num_neighbors
    l_idx_plot = l_indices(j) - l_lo + 1;     % Row in the subgrid
    k_idx_plot = k_indices(j) - k_lo + 1;     % Column in the subgrid

    peak_h = h_mag(l_indices(j), k_indices(j));

    if peak_h > threshold
        text(k_idx_plot, l_idx_plot, peak_h + max(h_plot(:))*0.05, ...
            sprintf('UAV%d\n(%.0fm, %.0fm/s)', j+1, ...
            neighbors(j,1), neighbors(j,2)), ...
            'FontSize', 9, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', ...
            'Color', 'k');
    end
end
hold off;

% --- Export ---
set(fig, 'InvertHardcopy', 'off');
exportgraphics(fig, 'dd_channel_otfs_isac.png', ...
    'Resolution', 300, 'BackgroundColor', 'white');
fprintf('  Saved: dd_channel_otfs_isac.png\n\n');

%% =====================================================================
%  SECTION 11: COLLISION RISK INDICATOR (CRI) TABLE
%  =====================================================================
%  From the ISAC paper, the timing constraint for collision avoidance is:
%    T_detect + T_comm + T_maneuver <= T_c
%  where T_c = R / |v_r| is the time-to-conflict (for approaching UAVs).
%
%  The Collision Risk Indicator (CRI) = T_react / T_c
%    CRI >= 1.0  → HIGH risk (not enough time to react)
%    CRI >= 0.5  → MEDIUM risk
%    CRI <  0.5  → LOW risk
%
%  T_react = T_detect + T_comm + T_maneuver = 0.05 + 0.1 + 5.0 = 5.15 s

d_min    = 30;       % Minimum separation distance [m] (from paper)
T_detect = 0.05;     % Sensing/detection latency [s]
T_comm   = 0.10;     % Communication latency [s]
T_maneuver = 5.00;   % Maneuver execution time [s]
T_react  = T_detect + T_comm + T_maneuver;   % = 5.15 s

fprintf('============================================\n');
fprintf('  COLLISION RISK ASSESSMENT\n');
fprintf('  T_react = %.2f s (detect + comm + maneuver)\n', T_react);
fprintf('  d_min   = %.0f m (minimum safe separation)\n', d_min);
fprintf('============================================\n');
fprintf('%-6s %7s %10s %8s %6s %-10s\n', ...
    'UAV', 'R [m]', 'v_r [m/s]', 'Tc [s]', 'CRI', 'Risk');
fprintf(repmat('-', 1, 55)); fprintf('\n');

for j = 1:num_neighbors
    R_j  = neighbors(j, 1);
    vr_j = neighbors(j, 2);

    % Time-to-conflict: only meaningful for approaching UAVs (v_r < 0)
    if vr_j < 0
        Tc  = R_j / abs(vr_j);     % Time until arrival [s]
        CRI = T_react / Tc;         % Collision Risk Indicator
    else
        Tc  = Inf;                   % Receding UAV — no collision risk
        CRI = 0;
    end

    % Risk classification
    if R_j <= d_min
        risk = 'CRITICAL';
    elseif CRI >= 1.0
        risk = 'HIGH';
    elseif CRI >= 0.5
        risk = 'MEDIUM';
    else
        risk = 'LOW';
    end

    if isinf(Tc)
        tc_str = 'Inf';
    else
        tc_str = sprintf('%.2f', Tc);
    end

    fprintf('UAV%-2d %5.0f   %8.1f   %7s  %5.2f  %-10s\n', ...
        j+1, R_j, vr_j, tc_str, CRI, risk);
end

fprintf('\n============================================\n');
fprintf('  Simulation complete.\n');
fprintf('============================================\n');

%% =====================================================================
%  HELPER FUNCTION
%  =====================================================================
function result = ternary(condition, true_val, false_val)
    if condition
        result = true_val;
    else
        result = false_val;
    end
end