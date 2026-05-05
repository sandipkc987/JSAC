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
rng("shuffle");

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
delta_R  = c / (2 * B);         % Range resolution  = 4.88 m
delta_v  = lambda_c / (2 * Tf); % Velocity resolution = 1.46 m/s

% Physical scenario limits from Parameter Proposal
Rs       = 500;             % Sensing radius [m]
vmax_uav = 30;              % Per-UAV max speed [m/s]
vmin_uav = 10;              % Min per-UAV speed [m/s]
vrel_max = 2 * vmax_uav;    % Max radial closure speed [m/s] = 60

% DD grid coverage
R_grid_max = M * delta_R;               % Full delay axis = 2499 m
v_grid_max = (N/2) * delta_v;           % Full velocity axis = 187 m/s
l_Rs_max   = floor(Rs / delta_R);       % Max delay bin within Rs  ~ 102
k_vrel_max = floor(vrel_max / delta_v); % Max Doppler bin for 60 m/s ~ 41

% CP and frame
CP_length  = 16;
numFrames  = 1;
SNR_dB     = 25;

% -----------------------------------------------------------------------
%  3D AIRSPACE — full rectangular corridor (paper Sec. III, Eq. 5)
%  V = [0, Lx] x [0, Ly] x [hmin, hmax]
%  Paper defines ego UAV inside this corridor; we place ego at centre.
% -----------------------------------------------------------------------
Lx   = 2 * Rs;   % corridor width  = 1000 m  (2 * sensing radius)
Ly   = 2 * Rs;   % corridor depth  = 1000 m
hmin = 100;       % altitude floor  [m]
hmax = 200;       % altitude ceiling [m]
H    = hmax - hmin;           % altitude thickness = 100 m  (paper Eq. 5)
V_vol = Lx * Ly * H;          % total airspace volume [m^3]  (paper Eq. 5)

% -----------------------------------------------------------------------
%  PPP DENSITY — set lambda_uav directly; expected count follows [Eq. 6]
%  lambda_uav = density [UAVs / m^3]
%  E[N(V)] = lambda_uav * |V|  (paper Eq. 6)
%  Tune lambda_uav to control expected number of UAVs in the corridor.
%  At 7e-8 UAVs/m^3 and |V|=1e8 m^3 => E[N] ~ 7 (1 ego + ~6 neighbors).
% -----------------------------------------------------------------------
lambda_uav = 7e-8;                     % PPP intensity [UAVs / m^3]
E_N_total  = lambda_uav * V_vol;       % implied expected UAV count

% Minimum separation (paper Eq. 8: dij >= dmin)
dmin = 30;                  % [m]

% CP and frame (already set above)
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
fprintf('------------------------------------------------------------\n');
fprintf('PPP intensity    lambda_uav = %.4e UAVs/m^3\n', lambda_uav);
fprintf('Airspace volume  |V|        = %.0f m^3  (%dx%dx%d)\n', V_vol, Lx, Ly, H);
fprintf('E[N(V)] = lambda*|V|        = %.1f UAVs\n', lambda_uav * V_vol);
fprintf('dmin (min separation)       = %d m\n', dmin);
fprintf('============================================================\n\n');

%% =====================================================================
%  SECTION 2: UAV TOOLBOX — SCENARIO AND PLATFORM SETUP
%  =====================================================================
%  uavScenario requires UAV Toolbox (Aerospace / UAV System Toolbox).
%  Each UAV is a uavPlatform with an initial 3D pose (position + heading).
%  The full state vector Si(t) = [xi, yi, zi, vx, vy, vz, psi]^T [Eq.2]
%  is stored: position in InitialPosition, velocity in InitialVelocity,
%  and heading psi is computed from the horizontal velocity components.
%
%  NOTE: Ego UAV position is set here as centre of the corridor volume.
%  Neighbor UAV platforms are added in Section 4 after PPP placement.

fprintf('Setting up UAV Toolbox scenario...\n');

scene = uavScenario('UpdateRate', 1/Tf, 'StopTime', Tf*10);

% --- Ego UAV (UAV 1) at corridor centre ---
% Position = [Lx/2, Ly/2, (hmin+hmax)/2] — defined numerically here
% and again symbolically in Section 3 using the same formula.
pos_ego  = [Lx/2,  Ly/2,  (hmin+hmax)/2];   % centre of V  [m]
vel_ego  = [vmax_uav, 0, 0];                 % cruising along +x [m/s]
psi_ego  = atan2(vel_ego(2), vel_ego(1));    % heading = 0 rad (east)

egoUAV = uavPlatform('UAV1', scene, 'ReferenceFrame', 'NED', ...
             'InitialPosition', pos_ego, ...
             'InitialVelocity', vel_ego);

fprintf('  UAV1 (ego): pos=[%.0f, %.0f, %.0f] m   vel=[%.0f, %.0f, %.0f] m/s   psi=%.2f rad\n', ...
    pos_ego(1), pos_ego(2), pos_ego(3), ...
    vel_ego(1), vel_ego(2), vel_ego(3), psi_ego);

%% =====================================================================
%  SECTION 3: PPP UAV PLACEMENT IN FULL 3D CORRIDOR VOLUME
%  =====================================================================
%  This section implements the spatial part of the paper's UAV model:
%
%    STEP 1: Draw total UAV count from Poisson distribution
%            N(V) ~ Poisson(lambda_uav * |V|)                    [Eq. 6]
%
%    STEP 2: Place non-ego UAV candidates i.i.d. uniformly in
%            V = [0,Lx] x [0,Ly] x [hmin,hmax]                  [Eq. 3, Eq. 5]
%
%    STEP 3: Apply minimum-separation thinning using dmin         [Eq. 8]
%
%    STEP 4: Assign each retained UAV an instantaneous 3D velocity
%            state and heading psi. This approximates the mobility
%            model at one time instant, but does NOT simulate the full
%            random-waypoint trajectory evolution of Eqs. (9)-(11).
%
%    STEP 5: Keep only UAVs within sensing range Rs of the ego UAV.
%
%    STEP 6: Apply a sensing-SNR visibility test.
%
%  IMPORTANT MODELING NOTE:
%  The initial candidate set is a homogeneous PPP draw in V.
%  After dmin thinning, the final retained point set is no longer a
%  pure PPP; it is a hard-core-thinned PPP realization.
% =====================================================================

fprintf('=== SECTION 3: PPP placement in V = [0,%d]x[0,%d]x[%d,%d] ===\n', ...
    Lx, Ly, hmin, hmax);

% -----------------------------------------------------------------------
%  STEP 1: Draw UAV count from Poisson distribution  (paper Eq. 6)
%  Total UAV count includes ego UAV.
% -----------------------------------------------------------------------
N_total_draw = poissrnd(lambda_uav * V_vol);    % total UAVs incl. ego
N_others     = max(0, N_total_draw - 1);        % all non-ego candidates

fprintf('  PPP draw: N(V) ~ Poisson(%.4e x %.0f) = %d  (non-ego candidates = %d)\n', ...
    lambda_uav, V_vol, N_total_draw, N_others);

% -----------------------------------------------------------------------
%  STEP 2: Place N_others points i.i.d. Uniform in full volume V
% -----------------------------------------------------------------------
if N_others > 0
    cand_x = Lx   * rand(N_others, 1);
    cand_y = Ly   * rand(N_others, 1);
    cand_z = hmin + H * rand(N_others, 1);
    cand_pos = [cand_x, cand_y, cand_z];
else
    cand_pos = zeros(0, 3);
end

% -----------------------------------------------------------------------
%  STEP 3: Hard-core thinning to enforce dmin                    [Eq. 8]
% -----------------------------------------------------------------------
keep = true(N_others, 1);

for ii = 1:N_others
    if ~keep(ii), continue; end

    % Check against ego UAV
    if norm(cand_pos(ii,:) - pos_ego) < dmin
        keep(ii) = false;
        continue;
    end

    % Check against earlier retained UAVs
    for jj = 1:ii-1
        if keep(jj) && norm(cand_pos(ii,:) - cand_pos(jj,:)) < dmin
            keep(ii) = false;
            break;
        end
    end
end

cand_pos_kept = cand_pos(keep, :);
N_kept = size(cand_pos_kept, 1);
fprintf('  After dmin thinning: %d / %d candidates kept\n', N_kept, N_others);

% -----------------------------------------------------------------------
%  STEP 4: Instantaneous random motion state inspired by the paper's
%          mobility model. This does not simulate waypoint sequences or
%          time evolution; it assigns one current velocity vector per UAV.
%          Speed ~ Uniform[vmin, vmax]  [Eq. 9]
%          Heading psi ~ Uniform[0, 2*pi]  stored as explicit state  [Eq. 2]
% -----------------------------------------------------------------------
if N_kept > 0
    cand_spd = vmin_uav + (vmax_uav - vmin_uav) * rand(N_kept, 1);
    cand_psi = 2 * pi * rand(N_kept, 1);            % heading angle [rad]
    cand_phi = (rand(N_kept, 1) - 0.5) * (pi/3);   % mild elevation angle

    cand_vel = [cand_spd .* cos(cand_phi) .* cos(cand_psi), ...
                cand_spd .* cos(cand_phi) .* sin(cand_psi), ...
                cand_spd .* sin(cand_phi)];
else
    cand_spd = zeros(0, 1);
    cand_psi = zeros(0, 1);
    cand_phi = zeros(0, 1);
    cand_vel = zeros(0, 3);
end

% -----------------------------------------------------------------------
%  STEP 5: Keep only UAVs within sensing range Rs of ego UAV      [Eq. 7]
%          Uses full 3D Euclidean distance.
% -----------------------------------------------------------------------
if N_kept > 0
    dist_to_ego = vecnorm(cand_pos_kept - pos_ego, 2, 2);
else
    dist_to_ego = zeros(0, 1);
end

in_range = dist_to_ego <= Rs;

% -----------------------------------------------------------------------
% -----------------------------------------------------------------------
% STEP 6: Sensing-SNR visibility test  (paper Sec. III-C)
%
% Monostatic radar sensing model with OTFS processing gain.
% Received echo power follows the radar equation and decays as d^4.
% The OTFS receiver coherently processes the full DD grid, giving an
% ideal processing gain of M*N.
%
% beta_s is derived from the sensing radius Rs. Therefore, the SNR
% condition is consistent with the geometric sensing range.
% -----------------------------------------------------------------------

Ptx = 1.0;                            % Transmit power [W]
G = 1;                                % Antenna gain, linear scale
sigma = 1;                            % Radar cross-section [m^2]

N0 = 1.38e-23 * 290 * 10^(10/10);     % Noise PSD [W/Hz], 10 dB NF
proc_gain = M * N;                    % OTFS coherent processing gain

% SNR threshold derived at the sensing-radius boundary
beta_s = (Ptx * G^2 * lambda_c^2 * sigma * proc_gain) / ...
         ((4*pi)^3 * Rs^4 * N0 * B);

fprintf('  beta_s derived from Rs=%dm: %.4e  (%.1f dB)\n', ...
    Rs, beta_s, 10*log10(beta_s));

snr_sense = zeros(N_kept, 1);

for ii = 1:N_kept

    d_ii = dist_to_ego(ii);

    if d_ii > 0

        Pr_ii = (Ptx * G^2 * lambda_c^2 * sigma) / ...
                ((4*pi)^3 * d_ii^4);

        snr_raw = Pr_ii / (N0 * B);

        snr_sense(ii) = snr_raw * proc_gain;

    end
end

if any(snr_sense > 0)
    fprintf('  Sensing SNR range: %.1f dB to %.1f dB (threshold = %.1f dB)\n', ...
        10*log10(min(snr_sense(snr_sense > 0))), ...
        10*log10(max(snr_sense)), ...
        10*log10(beta_s));
else
    fprintf('  No retained candidates after thinning; no sensing SNR values.\n');
end

link_ok = snr_sense >= beta_s;

neighbor_mask = in_range & link_ok;

accepted_pos = cand_pos_kept(neighbor_mask, :);
accepted_vel = cand_vel(neighbor_mask, :);
accepted_psi = cand_psi(neighbor_mask);

num_neighbors = size(accepted_pos, 1);

fprintf('  In sensing range (d<=Rs=%dm): %d UAVs\n', Rs, sum(in_range));
fprintf('  Sensing SNR >= threshold:     %d UAVs\n', sum(link_ok));
fprintf('  Final visible neighbors:      %d UAVs\n\n', num_neighbors);

%% =====================================================================
%  SECTION 4: REGISTER NEIGHBOR UAVS IN TOOLBOX + COMPUTE R, vr
%  =====================================================================
%  For each visible neighbor UAV:
%   - Register as uavPlatform in the scene using position and velocity
%   - Compute range R = ||xj - xi||                         [Eq. 8]
%   - Compute LOS unit vector u_hat = (xj-xi)/R             [Eq. 13]
%   - Compute radial velocity vr = (vj-vi)^T * u_hat        [Eq. 14]
%   - Store explicit heading psi_j associated with the current
%     instantaneous horizontal motion state

% Early exit: if this PPP realization produced no visible neighbors,
% that is a valid stochastic outcome — do not fabricate UAVs.
if num_neighbors == 0
    warning(['No visible neighbors in this PPP realization. ' ...
             'Ending run. Re-run with a different RNG seed or ' ...
             'increase lambda_uav in Section 1.']);
    return;
end

platform_names = cell(num_neighbors, 1);
ranges_m       = zeros(1, num_neighbors);
radial_v_ms    = zeros(1, num_neighbors);
heading_rad    = zeros(1, num_neighbors);   % explicit psi(t) per UAV [Eq.2]

fprintf('%-6s %7s %7s %7s | %6s %6s %6s | %6s %8s %7s\n', ...
    'UAV', 'x[m]', 'y[m]', 'z[m]', 'vx', 'vy', 'vz', 'R[m]', 'vr[m/s]', 'psi[rad]');
fprintf(repmat('-',1,88)); fprintf('\n');

for j = 1:num_neighbors
    pname = sprintf('UAV%d', j+1);
    platform_names{j} = pname;

    % Register in UAV Toolbox — stores full Si(t) state [Eq. 2]
    uavPlatform(pname, scene, 'ReferenceFrame', 'NED', ...
        'InitialPosition', accepted_pos(j,:), ...
        'InitialVelocity', accepted_vel(j,:));

    % Range: Euclidean distance [Eq. 8]
    diff_pos  = accepted_pos(j,:) - pos_ego;
    R_j       = norm(diff_pos);

    % LOS unit vector [Eq. 13]
    u_hat     = diff_pos / R_j;

    % Relative velocity [Eq. 12]
    rel_vel   = accepted_vel(j,:) - vel_ego;

    % Radial velocity component [Eq. 14]
    vr_j      = dot(rel_vel, u_hat);

    % Explicit heading psi_j = atan2(vy, vx)  [Eq. 2 state component]
    psi_j     = accepted_psi(j);   % already stored from waypoint draw

    ranges_m(j)    = R_j;
    radial_v_ms(j) = vr_j;
    heading_rad(j) = psi_j;

    fprintf('UAV%-2d %7.1f %7.1f %7.1f | %6.2f %6.2f %6.2f | %6.1f %8.2f %7.3f\n', ...
        j+1, accepted_pos(j,1), accepted_pos(j,2), accepted_pos(j,3), ...
        accepted_vel(j,1), accepted_vel(j,2), accepted_vel(j,3), ...
        R_j, vr_j, psi_j);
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
%% =====================================================================
%% =====================================================================
%  SECTION 12: VISUALIZATION  — NO HEATMAP VERSION
%
%  Figure 1 (DD heatmap) has been removed entirely.
%  Remaining plots:
%    Figure 1 — 3D UAV positions in the airspace  (was Figure 2)
%    Figure 2 — Zoomed 3D bar plot around detected DD peaks (was Figure 3)
%  =====================================================================

% -----------------------------------------------------------------------
%  Pre-compute bin indices and physical axes
%  (needed for Figure 2 bar plot)
% -----------------------------------------------------------------------
l_indices = mod((l_pilot-1) + l_bins, M) + 1;
k_indices = mod((k_pilot-1) + k_bins, N) + 1;
k_signed  = k_bins;   % already wrapped to [-N/2, N/2-1]

colors_m  = lines(num_neighbors);   % one distinct colour per neighbor UAV
%% =====================================================================
%  FIGURE 0 (NEW) — VIRTUAL DD GRID  (Full grid with physical axes)
%  =====================================================================
%  PURPOSE: Show the FULL M x N DD grid with physical axis labels.
%  - X axis: Radial velocity in m/s, spanning [-N/2 * delta_v, +N/2 * delta_v]
%  - Y axis: Range in metres, spanning [0, M * delta_R]
%  - Blue dashed box: Sensing region [0, Rs] x [-vrel_max, +vrel_max]
%  - Each visible neighbor UAV plotted as a coloured circle at (vr, R)
%  - Detected UAVs = filled marker, Missed = hollow marker
%  - Pilot location always shown at (0, 0) as a red star
%  =====================================================================

fig_vdd = figure('Color','w','Position',[50 50 1000 700]);
ax_vdd  = axes('Parent', fig_vdd);
ax_vdd.Color      = 'w';          % axes background white
ax_vdd.XColor     = 'k';          % X axis tick + label black
ax_vdd.YColor     = 'k';          % Y axis tick + label black
ax_vdd.GridColor  = [0.4 0.4 0.4];
ax_vdd.GridAlpha  = 0.4;
ax_vdd.FontSize   = 12;
ax_vdd.LineWidth  = 0.8;
hold(ax_vdd, 'on');

% --- Full grid extent ---
v_full_min = -(N/2)   * delta_v;   % = -187.0 m/s
v_full_max =  (N/2-1) * delta_v;   % = +186.3 m/s  (last bin)
R_full_max = (M-1)    * delta_R;   % = 2494 m

% --- Draw the sensing region box (Rs x vrel_max) ---
sensing_box_v = [-vrel_max, vrel_max, vrel_max, -vrel_max, -vrel_max];
sensing_box_R = [0, 0, Rs, Rs, 0];
fill(ax_vdd, sensing_box_v, sensing_box_R, [0.85 0.93 1.0], ...
    'EdgeColor',[0 0.45 0.74], 'LineWidth', 2.0, 'LineStyle','--', ...
    'FaceAlpha', 0.35, 'DisplayName', ...
    sprintf('Sensing region: R \\leq %d m, |v_r| \\leq %.0f m/s', Rs, vrel_max));

% --- Pilot location (0, 0) ---
plot(ax_vdd, 0, 0, 'rp', 'MarkerSize', 18, 'MarkerFaceColor','r', ...
    'DisplayName', 'Pilot impulse (origin)');

% --- Plot each neighbor UAV ---
colors_vdd = lines(num_neighbors);
for j = 1:num_neighbors
    vr_j = radial_v_ms(j);
    R_j  = ranges_m(j);
    clr  = colors_vdd(j,:);
    lbl  = sprintf('UAV%d  (%.0f m, %.1f m/s)', j+1, R_j, vr_j);

    if detected(j)
        plot(ax_vdd, vr_j, R_j, 'o', ...
            'MarkerSize', 12, 'MarkerFaceColor', clr, 'MarkerEdgeColor','k', ...
            'LineWidth', 1.2, 'DisplayName', [lbl, ' ✓']);
    else
        plot(ax_vdd, vr_j, R_j, 'o', ...
            'MarkerSize', 12, 'MarkerFaceColor','none', 'MarkerEdgeColor', clr, ...
            'LineWidth', 2.0, 'DisplayName', [lbl, ' ✗ missed']);
    end

    % Label each UAV dot
    text(ax_vdd, vr_j + 1.5, R_j + 4, ...
        sprintf('  UAV%d\n  %.0f m\n  %.1f m/s', j+1, R_j, vr_j), ...
        'FontSize', 8, 'Color', clr, 'FontWeight','bold');
end

% --- Axes limits: full DD grid extent ---
xlim(ax_vdd, [v_full_min, v_full_max]);
ylim(ax_vdd, [0, R_full_max]);

% --- Grid lines at resolution steps (coarse for readability) ---
% Major ticks every 50 m/s on velocity axis, 500 m on range axis
ax_vdd.XTick = -150:50:150;
ax_vdd.YTick = 0:500:2500;
ax_vdd.FontSize = 12;
grid(ax_vdd, 'on');
box(ax_vdd, 'on');

% --- Axis labels with physical meaning ---
xlabel(ax_vdd, sprintf('Radial Velocity  v_r  [m/s]   (\\Deltav = %.2f m/s / bin)', delta_v), ...
    'FontSize', 13, 'FontWeight', 'bold');
ylabel(ax_vdd, sprintf('Range  R  [m]   (\\DeltaR = %.2f m / bin)', delta_R), ...
    'FontSize', 13, 'FontWeight', 'bold');

title(ax_vdd, { ...
    'Virtual OTFS Delay–Doppler Grid  (Full M \times N extent)', ...
    sprintf('M=%d bins \\times \\DeltaR=%.2f m = %.0f m total  |  N=%d bins \\times \\Deltav=%.2f m/s = \\pm%.0f m/s total', ...
        M, delta_R, R_full_max, N, delta_v, v_full_max), ...
    sprintf('Shaded box = sensing region (R_s=%d m, v_{rel,max}=%.0f m/s)  |  fc=%.0f GHz, B=%.2f MHz, Tf=%.3f ms', ...
        Rs, vrel_max, fc/1e9, B/1e6, Tf*1e3)}, ...
    'FontSize', 11, 'FontWeight','bold');
ax_vdd.Title.Color = 'k';

% --- Add secondary annotation: bin resolution lines inside sensing box ---
% Draw faint vertical lines at every 10 m/s inside sensing box
for v_line = -vrel_max:10:vrel_max
    plot(ax_vdd, [v_line v_line], [0 Rs], ':', 'Color', [0.7 0.7 0.7], ...
        'LineWidth', 0.5, 'HandleVisibility','off');
end
% Draw faint horizontal lines at every 50 m inside sensing box
for r_line = 0:50:Rs
    plot(ax_vdd, [-vrel_max vrel_max], [r_line r_line], ':', 'Color', [0.7 0.7 0.7], ...
        'LineWidth', 0.5, 'HandleVisibility','off');
end

% --- Legend ---
lg_vdd = legend(ax_vdd, 'Location','northeast');
lg_vdd.FontSize   = 9;
lg_vdd.EdgeColor  = [0.4 0.4 0.4];
lg_vdd.Color      = 'w';          % white legend background
lg_vdd.TextColor  = 'k';          % black legend text

hold(ax_vdd, 'off');

exportgraphics(fig_vdd, 'virtual_dd_grid.png', 'Resolution', 300, 'BackgroundColor','white');
fprintf('Saved: virtual_dd_grid.png\n');

%% =====================================================================
%  FIGURE 1 — 3D UAV Positions in the Airspace
%  =====================================================================
fig1 = figure('Color','w','Position',[100 80 980 750]);
ax1  = axes('Parent', fig1);

hold on;

% --- Sensing boundary circle centred on ego UAV ---
theta_c = linspace(0, 2*pi, 300);
cx = pos_ego(1) + Rs * cos(theta_c);
cy = pos_ego(2) + Rs * sin(theta_c);
cz = pos_ego(3) * ones(size(theta_c));
plot3(cx, cy, cz, 'b--', 'LineWidth', 2.0, 'DisplayName', ...
    sprintf('Sensing boundary (R_s = %d m)', Rs));

% --- Corridor boundary (dotted grey edges of V) ---
corners_x = [0, Lx, Lx, 0,  0];
corners_y = [0, 0,  Ly, Ly, 0];
plot3(corners_x, corners_y, hmin*ones(1,5), ':', ...
    'Color',[0.6 0.6 0.6],'LineWidth',0.8,'HandleVisibility','off');
plot3(corners_x, corners_y, hmax*ones(1,5), ':', ...
    'Color',[0.6 0.6 0.6],'LineWidth',0.8,'HandleVisibility','off');
for ci = 1:4
    plot3([corners_x(ci) corners_x(ci)], ...
          [corners_y(ci) corners_y(ci)], ...
          [hmin hmax], ':', 'Color',[0.6 0.6 0.6], ...
          'LineWidth',0.8,'HandleVisibility','off');
end

% --- Ego UAV (red triangle + velocity arrow) ---
scatter3(pos_ego(1), pos_ego(2), pos_ego(3), 220, 'r', 'filled', ...
    'Marker','^','DisplayName','Ego UAV (UAV1)');
text(pos_ego(1)+12, pos_ego(2)+12, pos_ego(3)+4, 'UAV1 (ego)', ...
    'FontSize',10,'FontWeight','bold','Color','r');
quiver3(pos_ego(1), pos_ego(2), pos_ego(3), ...
    vel_ego(1)*4, vel_ego(2)*4, vel_ego(3)*4, ...
    0, 'r', 'LineWidth',2.0,'HandleVisibility','off');

% --- Neighbor UAVs (coloured dots, velocity arrows, LOS lines) ---
for j = 1:num_neighbors
    clr = colors_m(j,:);

    scatter3(accepted_pos(j,1), accepted_pos(j,2), accepted_pos(j,3), ...
        130, clr, 'filled','Marker','o','HandleVisibility','off');

    text(accepted_pos(j,1)+10, accepted_pos(j,2)+10, accepted_pos(j,3)+4, ...
        sprintf('UAV%d\nR=%.0f m\nv_r=%.1f m/s', ...
        j+1, ranges_m(j), radial_v_ms(j)), ...
        'FontSize',8.5,'Color',clr,'FontWeight','bold');

    quiver3(accepted_pos(j,1), accepted_pos(j,2), accepted_pos(j,3), ...
        accepted_vel(j,1)*4, accepted_vel(j,2)*4, accepted_vel(j,3)*4, ...
        0, 'Color',clr,'LineWidth',1.4,'HandleVisibility','off');

    plot3([pos_ego(1) accepted_pos(j,1)], ...
          [pos_ego(2) accepted_pos(j,2)], ...
          [pos_ego(3) accepted_pos(j,3)], '--', ...
          'Color', min(clr*0.7+0.3, 1), ...
          'LineWidth',0.8,'HandleVisibility','off');
end

hold off;

% --- Axis styling ---
ax1.Color     = 'w';
ax1.XColor    = 'k';   ax1.YColor = 'k';   ax1.ZColor = 'k';
ax1.GridColor = [0.45 0.45 0.45];
ax1.GridAlpha = 0.30;
ax1.FontSize  = 12;
ax1.LineWidth = 0.8;

xlabel(ax1, 'X [m]',        'FontSize',13,'FontWeight','bold','Color','k');
ylabel(ax1, 'Y [m]',        'FontSize',13,'FontWeight','bold','Color','k');
zlabel(ax1, 'Altitude [m]', 'FontSize',13,'FontWeight','bold','Color','k');

title(ax1, sprintf( ...
    '3D UAV Positions — PPP in V=[0,%d]×[0,%d]×[%d,%d] m,  R_s=%d m,  %d neighbors', ...
    Lx, Ly, hmin, hmax, Rs, num_neighbors), ...
    'FontSize',12,'FontWeight','bold','Color','k');

lg = legend('Location','northeast');
lg.TextColor = 'k';  lg.EdgeColor = [0.4 0.4 0.4];
lg.Color     = 'w';  lg.FontSize  = 10;

xlim([0 Lx]);  ylim([0 Ly]);  zlim([hmin hmax]);
grid on;  box on;  view(35, 25);

exportgraphics(fig1,'uav_3d_positions.png','Resolution',300,'BackgroundColor','white');
fprintf('Saved: uav_3d_positions.png\n');


%% =====================================================================
%  FIGURE 2 — Zoomed 3D Bar Plot Around Detected DD Peaks
%  =====================================================================
%
%  HOW ZOOM WINDOW IS CHOSEN (for professor):
%    - l_lo = min delay bin of detected UAVs  - 6 bins padding
%    - l_hi = max delay bin of detected UAVs  + 6 bins padding
%    - k_s_lo = min Doppler bin of detected UAVs - 6 bins padding
%    - k_s_hi = max Doppler bin of detected UAVs + 6 bins padding
%    - Convert bin indices to metres:  range = (bin-1) * delta_R
%    - Convert bin indices to m/s:     velocity = bin * delta_v
%  =====================================================================

l_det = l_indices(detected);

if any(detected)

    l_margin = 6;
    k_margin = 6;

    l_lo = max(1,  min(l_det) - l_margin);
    l_hi = min(M,  max(l_det) + l_margin);

    k_s_lo    = min(k_signed(detected)) - k_margin;
    k_s_hi    = max(k_signed(detected)) + k_margin;
    k_s_range = k_s_lo : k_s_hi;
    k_g_range = mod(k_s_range, N) + 1;

    h_plot = h_mag(l_lo:l_hi, k_g_range);

    % Physical axis values
    r_axis = ((l_lo:l_hi) - 1) * delta_R;   % Range [m] per row
    v_axis = k_s_range * delta_v;            % Velocity [m/s] per col

    n_rows = size(h_plot, 1);
    n_cols = size(h_plot, 2);

    fprintf('\n--- Zoom window ---\n');
    fprintf('  Range    : %.0f – %.0f m   (bins %d – %d, margin=%d)\n', ...
        r_axis(1), r_axis(end), l_lo, l_hi, l_margin);
    fprintf('  Velocity : %.1f – %.1f m/s (bins %d – %d, margin=%d)\n\n', ...
        v_axis(1), v_axis(end), k_s_lo, k_s_hi, k_margin);

    fig2 = figure('Color','w','Position',[150 50 1100 750]);
    b = bar3(h_plot, 1);
    colormap(jet);
    for kk = 1:length(b)
        zd = b(kk).ZData;
        b(kk).CData     = zd;
        b(kk).FaceColor = 'interp';
        b(kk).EdgeColor = 'none';
    end

    ax2 = gca;
    ax2.Color      = 'w';
    ax2.XColor     = 'k';   ax2.YColor = 'k';   ax2.ZColor = 'k';
    ax2.GridColor  = [0.4 0.4 0.4];
    ax2.GridAlpha  = 0.25;
    ax2.FontSize   = 11;
    ax2.LineWidth  = 0.8;
    ax2.Projection = 'perspective';

    % -------------------------------------------------------------------
    %  ROUND-NUMBER TICK LABELS
    %  bar3 uses integer bin indices 1,2,3... on both axes by default.
    %  We override with physical values snapped to round numbers.
    %
    %  X axis = columns = Radial Velocity  → multiples of 10 m/s
    %  Y axis = rows    = Range            → multiples of 100 m
    %                                        (50 m if window < 100 m)
    % -------------------------------------------------------------------

    % X: velocity ticks at every 10 m/s
    v_targets = (-200:10:200);
    v_targets = v_targets(v_targets >= v_axis(1) & v_targets <= v_axis(end));
    v_ticks   = zeros(1, length(v_targets));
    v_labels  = cell(1,  length(v_targets));
    for ti = 1:length(v_targets)
        [~, idx]     = min(abs(v_axis - v_targets(ti)));
        v_ticks(ti)  = idx;
        v_labels{ti} = sprintf('%.0f', v_targets(ti));
    end
    [v_ticks, ia] = unique(v_ticks);
    v_labels = v_labels(ia);
    ax2.XTick      = v_ticks;
    ax2.XTickLabel = v_labels;

    % Y: range ticks at every 100 m (fall back to 50 m for small windows)
    step_r = 100;
    if (r_axis(end) - r_axis(1)) < 150,  step_r = 50;  end
    r_targets = (0 : step_r : 5000);
    r_targets = r_targets(r_targets >= r_axis(1) & r_targets <= r_axis(end));
    if isempty(r_targets)
        r_targets = [r_axis(1), r_axis(end)];
    end
    r_ticks  = zeros(1, length(r_targets));
    r_labels = cell(1,  length(r_targets));
    for ti = 1:length(r_targets)
        [~, idx]     = min(abs(r_axis - r_targets(ti)));
        r_ticks(ti)  = idx;
        r_labels{ti} = sprintf('%.0f', r_targets(ti));
    end
    [r_ticks, ia] = unique(r_ticks);
    r_labels = r_labels(ia);
    ax2.YTick      = r_ticks;
    ax2.YTickLabel = r_labels;

    % --- Axis labels and title ---
    xlabel('Radial Velocity  \nu  [m/s]', 'FontSize',13,'FontWeight','bold','Color','k');
    ylabel('Range  [m]',                  'FontSize',13,'FontWeight','bold','Color','k');
    zlabel('|h(\tau,\nu)|',               'FontSize',12,'Color','k');

    title({'OTFS-ISAC: Delay-Doppler Response — Zoomed Around Detections', ...
        sprintf('Range window: %.0f – %.0f m   |   Velocity window: %.0f – %.0f m/s   |   \\DeltaR=%.2f m  \\Delta\\nu=%.2f m/s', ...
        r_axis(1), r_axis(end), v_axis(1), v_axis(end), delta_R, delta_v)}, ...
        'FontSize',12,'FontWeight','bold','Color','k');

    zlim([0, max(h_plot(:)) * 1.15]);
    grid on;  box on;  view(-50, 25);

    % --- UAV labels at each detected peak ---
    hold on;
    j_det_idx = find(detected);
    for jj = 1:length(j_det_idx)
        j  = j_det_idx(jj);
        li = l_indices(j) - l_lo + 1;
        ki = find(k_s_range == k_signed(j), 1);
        if ~isempty(ki) && li >= 1 && li <= n_rows && ki >= 1 && ki <= n_cols
            peak_z = h_mag(l_indices(j), k_indices(j));
            text(ki, li, peak_z + max(h_plot(:))*0.08, ...
                sprintf('UAV%d\n(%.0f m, %.1f m/s)', ...
                j+1, ranges_m(j), radial_v_ms(j)), ...
                'FontSize',9,'FontWeight','bold', ...
                'HorizontalAlignment','center','Color','k', ...
                'BackgroundColor',[1 1 1 0.75], ...
                'EdgeColor',[0.4 0.4 0.4]);
        end
    end
    hold off;

    exportgraphics(fig2,'dd_bar3d_zoomed.png','Resolution',300,'BackgroundColor','white');
    fprintf('Saved: dd_bar3d_zoomed.png\n');

else
    fprintf('No detections — skipping 3D bar plot.\n');
end

fprintf('\nVisualization complete.\n');
%  SECTION 13: SAVE WORKSPACE TO .MAT FILE
%  =====================================================================
%  Saves all simulation variables so you can:
%    1. Reload results instantly without re-running the full sim
%    2. Feed directly into liveView_OTFS_ISAC.m for the 3D viewer
%    3. Do further analysis later (BER curves, RMSE stats, etc.)
%
%  HOW TO RELOAD:
%    load('C:\Users\sandy\Downloads\ISAC CODE\OTFS_ISAC_workspace_latest.mat')
%
%  HOW TO USE WITH LIVE VIEWER (after reloading):
%    run('liveView_OTFS_ISAC.m')
% =====================================================================

% Save folder
save_folder = 'C:\Users\sandy\Downloads\ISAC CODE';

% Create folder if it does not exist
if ~exist(save_folder, 'dir')
    mkdir(save_folder);
end

% Build a timestamped filename so each run is saved separately
timestamp  = datestr(now, 'yyyymmdd_HHMMSS');
mat_fname  = fullfile(save_folder, sprintf('OTFS_ISAC_workspace_%s.mat', timestamp));

% Also save a fixed-name "latest" file for easy access
mat_latest = fullfile(save_folder, 'OTFS_ISAC_workspace_latest.mat');

% -----------------------------------------------------------------------
%  Variables to save — grouped by category
% -----------------------------------------------------------------------

% System parameters
sys_vars = {'c','fc','lambda_c','M','N','deltaF','B','T','Tf', ...
            'delta_R','delta_v','Rs','vmax_uav','vmin_uav','vrel_max', ...
            'R_grid_max','v_grid_max','l_Rs_max','k_vrel_max', ...
            'CP_length','numFrames','SNR_dB', ...
            'Lx','Ly','hmin','hmax','H','V_vol','lambda_uav','E_N_total','dmin', ...
            'Ptx','N0','beta_s'};

% PPP UAV placement results
ppp_vars  = {'N_total_draw','N_others','N_kept','num_neighbors', ...
             'accepted_pos','accepted_vel','accepted_psi', ...
             'dist_to_ego','in_range','snr_sense','link_ok'};

% Ego UAV state
ego_vars  = {'pos_ego','vel_ego','psi_ego'};

% Per-UAV sensing results (range, velocity, DD bins)
sense_vars = {'ranges_m','radial_v_ms','heading_rad', ...
              'delays_s','dopplers_Hz','l_bins','k_bins','alpha', ...
              'l_indices','k_indices','k_signed','uav_index'};

% OTFS signal matrices
otfs_vars = {'X_DD','X_TF','X_delayTime', ...
             'Y_delayTime','Y_TF','Y_DD', ...
             'h_mag','h_full','h_disp', ...
             'dftmtx_freqDim','dftmtx_timeDim', ...
             'CIR'};

% Detection results
det_vars  = {'noise_floor','threshold','detected'};

% Collect only variables that actually exist in the current workspace
all_requested = [sys_vars, ppp_vars, ego_vars, sense_vars, otfs_vars, det_vars];
exist_mask = cellfun(@(v) exist(v, 'var') == 1, all_requested);
all_exist = all_requested(exist_mask);

% Save timestamped copy
save(mat_fname, all_exist{:}, '-v7.3');

% Save "latest" alias (overwrites each run)
save(mat_latest, all_exist{:}, '-v7.3');

fprintf('\n============================================================\n');
fprintf('  WORKSPACE SAVED\n');
fprintf('============================================================\n');
fprintf('  Timestamped : %s\n', mat_fname);
fprintf('  Latest alias: %s\n', mat_latest);
fprintf('\n  To reload:\n');
fprintf('    load(''%s'')\n', mat_latest);
fprintf('\n  To launch live 3D viewer after reloading:\n');
fprintf('    run(''liveView_OTFS_ISAC.m'')\n');
fprintf('============================================================\n');