%% ========================================================================
%  OTFS-ISAC: TILING + PEAK VISUALIZATION  (ISAC_1.pdf  Section IV)
%  ========================================================================
%  HOW TO RUN:
%    Option A — Standalone (recommended):
%      1. Run your ISAC main script first (it saves OTFS_ISAC_workspace_latest.mat)
%      2. Run this file:  >> tileImplementation
%         It will load the workspace automatically.
%
%    Option B — Pasted into the main script:
%      Paste everything below the "%% LOAD WORKSPACE" block (line ~50)
%      directly after Section 11 in your main script.
%      The load() call will be skipped because variables already exist.
%  ========================================================================

clc;
fprintf('\n============================================================\n');
fprintf('  SECTION T: DD GRID TILING  (ISAC_1.pdf  Section IV-B/C)\n');
fprintf('============================================================\n');

%% -----------------------------------------------------------------------
%  STEP 0: LOAD WORKSPACE
%  Loads the .mat file saved by your ISAC main script (Section 13).
%  If variables already exist in the workspace this block is skipped.
% -----------------------------------------------------------------------

% *** EDIT THIS PATH to match where your main script saves the .mat file ***
mat_path = 'C:\Users\sandy\Downloads\ISAC CODE\OTFS_ISAC_workspace_latest.mat';

% Only load if the key variable M is missing (i.e. fresh workspace)
if ~exist('M', 'var')
    if exist(mat_path, 'file')
        fprintf('Loading workspace from:\n  %s\n\n', mat_path);
        load(mat_path);
    else
        error(['Workspace file not found:\n  %s\n\n' ...
               'Either:\n' ...
               '  (a) Update mat_path at the top of this file, OR\n' ...
               '  (b) Run your ISAC main script first to generate the .mat file, OR\n' ...
               '  (c) Paste this block directly into your main script after Section 11.'], ...
               mat_path);
    end
end

%% -----------------------------------------------------------------------
%  STEP 1: DERIVE ANY VARIABLES THAT MIGHT BE MISSING FROM OLDER SAVES
%  All of these are defined in Section 1 of your ISAC main script.
%  Safe to run even if variables already exist — values are identical.
% -----------------------------------------------------------------------

% Speed of light (universal constant — always safe to redefine)
c_light = 299792458;

% Re-derive DD resolutions from core parameters (always saved)
delta_R = c_light / (2 * M * deltaF);
delta_v = (c_light / fc) / (2 * N * (1/deltaF));

% Sensing limits
l_Rs_max   = floor(Rs / delta_R);
k_vrel_max = floor((2 * vmax_uav) / delta_v);

% Doppler bins wrapped to [-N/2, N/2-1]
k_signed = mod(k_bins + N/2, N) - N/2;

fprintf('  System check:\n');
fprintf('    M=%d  N=%d  delta_R=%.2f m  delta_v=%.2f m/s\n', M, N, delta_R, delta_v);
fprintf('    Rs=%d m  =>  l_Rs_max=%d bins\n', Rs, l_Rs_max);
fprintf('    vrel_max=%.0f m/s  =>  k_vrel_max=%d bins\n', 2*vmax_uav, k_vrel_max);
fprintf('    num_neighbors = %d\n\n', num_neighbors);

%% -----------------------------------------------------------------------
%  STEP 2: TILE GEOMETRY  (paper Eqs. 15-18)
%
%  The full M x N DD grid is split into P delay groups x Q Doppler groups.
%  Each resulting tile T_{p,q} = D_p x V_q is a disjoint rectangle.
%  One tile is assigned to ego UAV; one tile per visible neighbor UAV.
%
%  Tile sizing rule:
%    tile_M >= l_Rs_max + 4   (delay span covers full sensing range + margin)
%    tile_N >= 2*k_vrel_max+4 (Doppler span covers +/-vrel_max + margin)
% -----------------------------------------------------------------------

K       = num_neighbors;    % number of visible neighbor UAVs
K_total = K + 1;            % total tiles needed (including ego)

min_tile_M = l_Rs_max + 4;
min_tile_N = 2 * k_vrel_max + 4;

P      = max(1, floor(M / min_tile_M));
tile_M = floor(M / P);

Q      = max(1, floor(N / min_tile_N));
tile_N = floor(N / Q);

% Expand Q if not enough tiles for all UAVs
if P * Q < K_total
    Q      = ceil(K_total / P);
    tile_N = floor(N / Q);
end

tile_M = floor(M / P);
tile_N = floor(N / Q);

fprintf('  Tiling: P=%d delay partitions x Q=%d Doppler partitions = %d tiles\n', P, Q, P*Q);
fprintf('  Tile size: %d delay bins x %d Doppler bins\n', tile_M, tile_N);
fprintf('  Physical: %.1f m range span per tile,  %.1f m/s velocity span per tile\n\n', ...
    tile_M*delta_R, tile_N*delta_v);

%% -----------------------------------------------------------------------
%  STEP 3: ASSIGN TILES TO UAVs
%  Ego  -> tile (p=0, q=0)
%  UAV k -> next tile in raster order
% -----------------------------------------------------------------------

tile_map   = -ones(M, N);
ego_p = 0;  ego_q = 0;
tile_map(ego_p*tile_M+1:(ego_p+1)*tile_M, ego_q*tile_N+1:(ego_q+1)*tile_N) = 0;

assigned_p = zeros(1, K);
assigned_q = zeros(1, K);
tile_count = 1;

for k = 1:K
    found = false;
    attempts = 0;
    while ~found && attempts < P*Q*2
        attempts = attempts + 1;
        p_try = mod(tile_count, P);
        q_try = floor(tile_count / P);
        tile_count = tile_count + 1;
        if q_try >= Q, continue; end
        r_lo = p_try*tile_M + 1;  r_hi = (p_try+1)*tile_M;
        c_lo = q_try*tile_N + 1;  c_hi = (q_try+1)*tile_N;
        if r_hi <= M && c_hi <= N
            tile_map(r_lo:r_hi, c_lo:c_hi) = k;
            assigned_p(k) = p_try;
            assigned_q(k) = q_try;
            found = true;
        end
    end
    if ~found
        warning('Could not assign tile for UAV%d. Using fallback.', k+1);
        assigned_p(k) = mod(k,P);
        assigned_q(k) = mod(floor(k/P), Q);
    end
end

fprintf('  Tile assignments:\n');
fprintf('    Ego UAV  -> tile (p=%d,q=%d)  delay bins [0..%d]  Doppler bins [0..%d]\n', ...
    ego_p, ego_q, tile_M-1, tile_N-1);
for k = 1:K
    p = assigned_p(k);  q = assigned_q(k);
    fprintf('    UAV%-2d    -> tile (p=%d,q=%d)  delay bins [%d..%d]  Doppler bins [%d..%d]\n', ...
        k+1, p, q, p*tile_M, (p+1)*tile_M-1, q*tile_N, (q+1)*tile_N-1);
end

%% -----------------------------------------------------------------------
%  STEP 4: PILOT / GUARD / DATA ALLOCATION  (paper Eq. 19, Section IV-C)
%
%  Within each tile:
%    PILOT  (1 bin at tile centre) — known reference impulse
%    GUARD  (ring of guard_l x guard_k bins) — zeroed buffer zone
%    DATA   (remaining bins)       — QPSK/QAM payload
% -----------------------------------------------------------------------

guard_l = min(l_Rs_max,   floor(tile_M/4));
guard_k = min(k_vrel_max, floor(tile_N/4));

fprintf('\n  Guard margins: delay=+/-%d bins (%.1f m),  Doppler=+/-%d bins (%.1f m/s)\n', ...
    guard_l, guard_l*delta_R, guard_k, guard_k*delta_v);

% Build tile_info struct
clear tile_info
tile_info(1).uav      = 0;
tile_info(1).r0       = ego_p*tile_M + 1;
tile_info(1).c0       = ego_q*tile_N + 1;
tile_info(1).rM       = (ego_p+1)*tile_M;
tile_info(1).cN       = (ego_q+1)*tile_N;
tile_info(1).r_pil    = ego_p*tile_M + 1 + floor(tile_M/2);
tile_info(1).c_pil    = ego_q*tile_N + 1 + floor(tile_N/2);
tile_info(1).detected = false;
tile_info(1).l_echo   = 0;
tile_info(1).k_echo   = 0;

for k = 1:K
    p = assigned_p(k);  q = assigned_q(k);
    tile_info(k+1).uav      = k;
    tile_info(k+1).r0       = p*tile_M + 1;
    tile_info(k+1).c0       = q*tile_N + 1;
    tile_info(k+1).rM       = (p+1)*tile_M;
    tile_info(k+1).cN       = (q+1)*tile_N;
    tile_info(k+1).r_pil    = p*tile_M + 1 + floor(tile_M/2);
    tile_info(k+1).c_pil    = q*tile_N + 1 + floor(tile_N/2);
    tile_info(k+1).l_echo   = l_indices(k);
    tile_info(k+1).k_echo   = k_indices(k);
    tile_info(k+1).detected = detected(k);
end

% symbol_type matrix: 0=unused, 1=pilot, 2=guard, 3=data
symbol_type = zeros(M, N);
for ti = 1:length(tile_info)
    r0   = tile_info(ti).r0;    rMt = min(tile_info(ti).rM, M);
    c0   = tile_info(ti).c0;    cNt = min(tile_info(ti).cN, N);
    rp   = tile_info(ti).r_pil;
    cp   = tile_info(ti).c_pil;

    symbol_type(r0:rMt, c0:cNt) = 3;

    r_g0 = max(r0,  rp-guard_l);  r_g1 = min(rMt, rp+guard_l);
    c_g0 = max(c0,  cp-guard_k);  c_g1 = min(cNt, cp+guard_k);
    symbol_type(r_g0:r_g1, c_g0:c_g1) = 2;

    if rp>=r0 && rp<=rMt && cp>=c0 && cp<=cNt
        symbol_type(rp, cp) = 1;
    end
end

%% -----------------------------------------------------------------------
%  STEP 5: PRINT ACCURACY TABLE
% -----------------------------------------------------------------------

fprintf('\n============================================================\n');
fprintf('  TILE ASSIGNMENT + SENSING ACCURACY\n');
fprintf('============================================================\n');
fprintf('%-6s  %-9s  %5s %5s | %9s %10s | %9s %10s | %8s %9s | %s\n', ...
    'UAV','Tile(p,q)','l','k', ...
    'R_true[m]','vr_true','R_est[m]','vr_est', ...
    'R_err[m]','v_err','Status');
fprintf('%s\n', repmat('-',1,98));

for k = 1:K
    R_est  = l_bins(k)*delta_R;  v_est = k_bins(k)*delta_v;
    R_err  = abs(R_est - ranges_m(k));
    v_err  = abs(v_est - radial_v_ms(k));
    st = 'DETECTED';  if ~detected(k), st = 'MISSED'; end
    fprintf('UAV%-2d  (%d,%d)       %5d %5d | %9.1f %10.2f | %9.1f %10.2f | %8.2f %9.2f | %s\n', ...
        k+1, assigned_p(k), assigned_q(k), l_bins(k), k_bins(k), ...
        ranges_m(k), radial_v_ms(k), R_est, v_est, R_err, v_err, st);
end

if any(detected)
    Re = abs(l_bins(detected)*delta_R - ranges_m(detected)');
    Ve = abs(k_bins(detected)*delta_v - radial_v_ms(detected)');
    fprintf('\n  RMSE (detected only):\n');
    fprintf('    Range    RMSE = %.2f m   (1 bin = %.2f m)\n',   sqrt(mean(Re.^2)), delta_R);
    fprintf('    Velocity RMSE = %.2f m/s (1 bin = %.2f m/s)\n', sqrt(mean(Ve.^2)), delta_v);
    fprintf('    Detection rate = %d/%d (%.0f%%)\n', sum(detected), K, 100*mean(detected));
end
fprintf('============================================================\n\n');

%% ======================================================================
%  FIGURE 1 — Full DD Grid: Tiled Layout (left)  +  |h| Heatmap (right)
%  ======================================================================
colors_uav   = lines(max(K+1, 3));
delay_axis   = (0:M-1) * delta_R;
doppler_axis = ((0:N-1) - N/2) * delta_v;

% Build RGB tile-layout image (M x N x 3)
img = ones(M, N, 3);

for ti = 1:length(tile_info)
    r0  = tile_info(ti).r0;    rMt = min(tile_info(ti).rM, M);
    c0  = tile_info(ti).c0;    cNt = min(tile_info(ti).cN, N);
    rp  = tile_info(ti).r_pil;
    cp  = tile_info(ti).c_pil;
    uid = tile_info(ti).uav;
    clr = colors_uav(uid+1,:);

    for ch = 1:3
        img(r0:rMt, c0:cNt, ch) = 0.72*clr(ch) + 0.28;   % data tint
    end

    r_g0 = max(r0, rp-guard_l);  r_g1 = min(rMt, rp+guard_l);
    c_g0 = max(c0, cp-guard_k);  c_g1 = min(cNt, cp+guard_k);
    img(r_g0:r_g1, c_g0:c_g1, 1) = 0.55*clr(1)+0.40;
    img(r_g0:r_g1, c_g0:c_g1, 2) = 0.45*clr(2)+0.40;
    img(r_g0:r_g1, c_g0:c_g1, 3) = 0.20*clr(3)+0.40;     % guard tint

    if rp>=r0 && rp<=rMt && cp>=c0 && cp<=cNt
        img(rp, cp, 1) = 1.0;
        img(rp, cp, 2) = 0.95;
        img(rp, cp, 3) = 0.0;    % pilot = yellow
    end
end

fig1 = figure('Color','w','Position',[40 40 1380 650]);

% --- LEFT: tile layout ---
ax_L = subplot(1,2,1);
imagesc(ax_L, doppler_axis, delay_axis, img);
axis(ax_L,'xy');
hold(ax_L,'on');

for p_idx = 0:P-1
    for q_idx = 0:Q-1
        r_lo = p_idx*tile_M;   r_hi = min((p_idx+1)*tile_M, M);
        c_lo = q_idx*tile_N;   c_hi = min((q_idx+1)*tile_N, N);
        d_lo = r_lo*delta_R;   d_hi = r_hi*delta_R;
        v_lo = (c_lo-N/2)*delta_v;  v_hi = (c_hi-N/2)*delta_v;
        rectangle(ax_L,'Position',[v_lo,d_lo,v_hi-v_lo,d_hi-d_lo], ...
            'EdgeColor','k','LineWidth',2.0);
        text(ax_L,(v_lo+v_hi)/2,(d_lo+d_hi)/2, ...
            sprintf('T_{%d,%d}',p_idx,q_idx), ...
            'HorizontalAlignment','center','FontSize',7,'Color',[0.2 0.2 0.2]);
    end
end

for k = 1:K
    rp_phys = (tile_info(k+1).r_pil-1)*delta_R;
    cp_phys = (tile_info(k+1).c_pil-1-N/2)*delta_v;
    plot(ax_L, cp_phys, rp_phys, 'y^','MarkerSize',9,'MarkerFaceColor','y', ...
        'LineWidth',1,'HandleVisibility','off');
end

for k = 1:K
    v_e = k_signed(k)*delta_v;
    d_e = (l_indices(k)-1)*delta_R;
    if detected(k)
        plot(ax_L, v_e, d_e, 'g+','MarkerSize',14,'LineWidth',2.5,'HandleVisibility','off');
        text(ax_L, v_e+delta_v, d_e+delta_R, ...
            sprintf(' UAV%d\n %.0fm\n %.1fm/s',k+1,ranges_m(k),radial_v_ms(k)), ...
            'FontSize',7,'Color','k','FontWeight','bold', ...
            'BackgroundColor',[1 1 0.85],'EdgeColor',[0.7 0.7 0]);
    else
        plot(ax_L, v_e, d_e, 'rx','MarkerSize',12,'LineWidth',2.5,'HandleVisibility','off');
    end
end

hold(ax_L,'on');
patch(ax_L,NaN,NaN,[0.82 0.91 1], 'EdgeColor','none','DisplayName','Data region');
patch(ax_L,NaN,NaN,[1 0.82 0.45],'EdgeColor','none','DisplayName','Guard region');
patch(ax_L,NaN,NaN,[1 0.95 0],   'EdgeColor','none','DisplayName','Pilot bin');
plot(ax_L,NaN,NaN,'g+','LineWidth',2,'DisplayName','Echo (detected)');
plot(ax_L,NaN,NaN,'rx','LineWidth',2,'DisplayName','Echo (missed)');
hold(ax_L,'off');

legend(ax_L,'Location','northeast','FontSize',8);
xlabel(ax_L,'Radial Velocity [m/s]','FontSize',11,'FontWeight','bold');
ylabel(ax_L,'Range [m]',            'FontSize',11,'FontWeight','bold');
title(ax_L, sprintf('DD Grid Tiling — %d tiles (%dx%d), %d UAVs',P*Q,P,Q,K+1), ...
    'FontSize',11,'FontWeight','bold');
xlim(ax_L,[doppler_axis(1) doppler_axis(end)]);
ylim(ax_L,[0 (M-1)*delta_R]);
ax_L.FontSize=10;  grid(ax_L,'on');

% --- RIGHT: |h| heatmap with tile overlay ---
ax_R = subplot(1,2,2);
h_centred = circshift(h_mag, N/2, 2);
imagesc(ax_R, doppler_axis, delay_axis, h_centred);
colormap(ax_R, jet);
cb = colorbar(ax_R);  cb.Label.String='|h(\tau,\nu)|';  cb.Label.FontSize=10;
axis(ax_R,'xy');
hold(ax_R,'on');

for p_idx = 0:P-1
    for q_idx = 0:Q-1
        r_lo=(p_idx)*tile_M;    r_hi=min((p_idx+1)*tile_M,M);
        c_lo=(q_idx)*tile_N;    c_hi=min((q_idx+1)*tile_N,N);
        rectangle(ax_R,'Position', ...
            [(c_lo-N/2)*delta_v, r_lo*delta_R, ...
             (c_hi-c_lo)*delta_v, (r_hi-r_lo)*delta_R], ...
            'EdgeColor','w','LineWidth',1.5,'LineStyle','--');
    end
end

d_Rs_line  = l_Rs_max * delta_R;
v_max_line = k_vrel_max * delta_v;
plot(ax_R,[doppler_axis(1) doppler_axis(end)],[d_Rs_line d_Rs_line], ...
    'c--','LineWidth',1.8,'DisplayName',sprintf('R_s = %d m',Rs));
plot(ax_R,[-v_max_line -v_max_line],[0 (M-1)*delta_R],'y--','LineWidth',1.4,'HandleVisibility','off');
plot(ax_R,[ v_max_line  v_max_line],[0 (M-1)*delta_R],'y--','LineWidth',1.4, ...
    'DisplayName',sprintf('v_{rel,max}=+/-%.0f m/s',v_max_line));

for k = 1:K
    v_e=k_signed(k)*delta_v;  d_e=(l_indices(k)-1)*delta_R;
    if detected(k)
        plot(ax_R,v_e,d_e,'w+','MarkerSize',14,'LineWidth',2.5,'HandleVisibility','off');
        text(ax_R,v_e+delta_v,d_e+delta_R,sprintf('UAV%d',k+1),'Color','w','FontSize',8,'FontWeight','bold');
    else
        plot(ax_R,v_e,d_e,'wx','MarkerSize',12,'LineWidth',2,'HandleVisibility','off');
    end
end
hold(ax_R,'off');

legend(ax_R,'Location','northeast','FontSize',8,'TextColor','w','Color',[0.15 0.15 0.15]);
xlabel(ax_R,'Radial Velocity [m/s]','FontSize',11,'FontWeight','bold');
ylabel(ax_R,'Range [m]',            'FontSize',11,'FontWeight','bold');
title(ax_R,'|h(\tau,\nu)| with Tile Boundaries','FontSize',11,'FontWeight','bold');
xlim(ax_R,[doppler_axis(1) doppler_axis(end)]);
ylim(ax_R,[0 (M-1)*delta_R]);
ax_R.FontSize=10;  grid(ax_R,'on');

exportgraphics(fig1,'dd_tiled_layout.png','Resolution',300,'BackgroundColor','white');
fprintf('Saved: dd_tiled_layout.png\n');

%% ======================================================================
%  FIGURE 2 — Per-UAV Tile Zoom (one subplot per detected UAV)
%  Shows: Data (blue) / Guard (orange) / Pilot (yellow) + echo peak star
%  ======================================================================

n_det = sum(detected);
if n_det == 0
    fprintf('No detections — skipping per-UAV tile zoom figure.\n');
else
    ncols  = min(3, n_det);
    nrows  = ceil(n_det / ncols);
    fig2   = figure('Color','w','Position',[80 60 430*ncols 400*nrows]);
    cmap_j = jet(256);

    det_list = find(detected);
    for di = 1:n_det
        k    = det_list(di);
        r0   = tile_info(k+1).r0;    rMt = min(tile_info(k+1).rM, M);
        c0   = tile_info(k+1).c0;    cNt = min(tile_info(k+1).cN, N);
        rp   = tile_info(k+1).r_pil;
        cp   = tile_info(k+1).c_pil;
        n_r  = rMt - r0 + 1;
        n_c  = cNt - c0 + 1;
        rp_loc = rp - r0 + 1;
        cp_loc = cp - c0 + 1;

        r_ax = ((r0-1):(rMt-1)) * delta_R;
        c_ax = ((c0-1):(cNt-1) - N/2) * delta_v;

        % Background: data=light blue
        bg = ones(n_r, n_c, 3);
        bg(:,:,1)=0.82;  bg(:,:,2)=0.91;  bg(:,:,3)=1.0;

        % Guard=orange
        r_g0=max(1,rp_loc-guard_l); r_g1=min(n_r,rp_loc+guard_l);
        c_g0=max(1,cp_loc-guard_k); c_g1=min(n_c,cp_loc+guard_k);
        bg(r_g0:r_g1,c_g0:c_g1,1)=1.0;
        bg(r_g0:r_g1,c_g0:c_g1,2)=0.82;
        bg(r_g0:r_g1,c_g0:c_g1,3)=0.45;

        % Pilot=yellow
        if rp_loc>=1&&rp_loc<=n_r&&cp_loc>=1&&cp_loc<=n_c
            bg(rp_loc,cp_loc,1)=1.0;
            bg(rp_loc,cp_loc,2)=1.0;
            bg(rp_loc,cp_loc,3)=0.0;
        end

        % Overlay |h| with alpha blending
        h_tile = h_mag(r0:rMt, c0:cNt);
        h_norm = h_tile ./ max(h_tile(:) + 1e-12);
        alph   = h_norm .^ 0.5;
        h_idx  = min(256, round(h_norm*255)+1);
        ov = zeros(n_r, n_c, 3);
        for ch = 1:3
            col_ch = cmap_j(:,ch);
            ov(:,:,ch) = reshape(col_ch(h_idx(:)), n_r, n_c);
        end
        comp = ov.*alph + bg.*(1-alph);

        ax_z = subplot(nrows, ncols, di);
        imagesc(ax_z, c_ax, r_ax, comp);
        axis(ax_z,'xy');
        hold(ax_z,'on');

        % Pilot marker
        v_pil=(cp-1-N/2)*delta_v;  d_pil=(rp-1)*delta_R;
        plot(ax_z,v_pil,d_pil,'y^','MarkerSize',12,'MarkerFaceColor','y', ...
            'LineWidth',1.5,'DisplayName','Pilot');

        % Guard boundary box
        v_gl=(c0+c_g0-2-N/2)*delta_v;  v_gh=(c0+c_g1-1-N/2)*delta_v;
        d_gl=(r0+r_g0-2)*delta_R;       d_gh=(r0+r_g1-1)*delta_R;
        rectangle(ax_z,'Position',[v_gl,d_gl,v_gh-v_gl,d_gh-d_gl], ...
            'EdgeColor',[0.9 0.45 0],'LineWidth',2,'LineStyle','--', ...
            'DisplayName','Guard boundary');

        % Echo peak star
        v_echo=k_signed(k)*delta_v;  d_echo=(l_indices(k)-1)*delta_R;
        r_loc=l_indices(k)-r0+1;     c_loc=k_indices(k)-c0+1;
        if r_loc>=1&&r_loc<=n_r&&c_loc>=1&&c_loc<=n_c
            plot(ax_z,v_echo,d_echo,'g*','MarkerSize',18,'LineWidth',2.5, ...
                'DisplayName','Echo peak');
        end
        hold(ax_z,'off');

        R_est=l_bins(k)*delta_R;  v_est=k_bins(k)*delta_v;
        title(ax_z, sprintf('UAV%d  Tile(p=%d,q=%d)\nR: %.0f m (true %.0f m)   v_r: %.1f (true %.1f) m/s', ...
            k+1,assigned_p(k),assigned_q(k),R_est,ranges_m(k),v_est,radial_v_ms(k)), ...
            'FontSize',9,'FontWeight','bold');
        xlabel(ax_z,'Radial Velocity [m/s]','FontSize',9);
        ylabel(ax_z,'Range [m]','FontSize',9);
        legend(ax_z,'Location','best','FontSize',7.5);
        xlim(ax_z,[c_ax(1) c_ax(end)]);
        ylim(ax_z,[r_ax(1) r_ax(end)]);
        grid(ax_z,'on');  ax_z.FontSize=9;
    end

    sgtitle(fig2,'Per-UAV Tile: Pilot / Guard / Data  +  Detected Echo Peak', ...
        'FontSize',12,'FontWeight','bold');
    exportgraphics(fig2,'dd_tile_zoom.png','Resolution',300,'BackgroundColor','white');
    fprintf('Saved: dd_tile_zoom.png\n');
end

fprintf('\n============================================================\n');
fprintf('  Tiling complete.  Output figures:\n');
fprintf('    dd_tiled_layout.png  (full grid + heatmap)\n');
fprintf('    dd_tile_zoom.png     (per-UAV tile zoom)\n');
fprintf('============================================================\n\n');