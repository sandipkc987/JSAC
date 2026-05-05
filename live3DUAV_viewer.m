%% ========================================================================
%  OTFS-ISAC  —  LIVE 3D UAV SCENARIO VIEWER  (v3)
%  ========================================================================
%  Shows a real-time animated 3D view of the multi-UAV ISAC scenario.
%  ========================================================================

clear; clc; close all;

%% =====================================================================
%  STEP 1: LOAD UAV STATE DATA
%  =====================================================================
mat_latest = 'C:\Users\sandy\Downloads\ISAC CODE\OTFS_ISAC_workspace_latest.mat';
fprintf('Loading from: %s\n', mat_latest);
load(mat_latest, 'pos_ego','vel_ego','accepted_pos','accepted_vel', ...
        'num_neighbors','ranges_m','radial_v_ms','Rs','hmin','hmax','Lx','Ly');
fprintf('  Loaded %d neighbor UAVs.\n', num_neighbors);


%% =====================================================================
%  STEP 2: NORMALISE TO GROUND-BASED Z = 0
%  =====================================================================
%  uavScenario world: z=0 is ground at the ReferenceLocation elevation.
%  Our data has absolute altitudes (100-200m above sea level).
%  Subtract hmin so drones fly visibly above the ground mesh.
%
%  pos_n(:,3) = altitude_absolute - hmin
%  H_scene    = hmax - hmin  = flight band thickness (e.g. 100m)

H_scene   = hmax - hmin;

pos_ego_n = [pos_ego(1:2),  pos_ego(3)  - hmin];
nb_pos_n  = [accepted_pos(:,1:2), accepted_pos(:,3) - hmin];

vel_ego_n = vel_ego;        % velocities are relative — no offset needed
nb_vel_n  = accepted_vel;

fprintf('  Ego altitude above ground: %.0f m\n', pos_ego_n(3));
fprintf('  Flight band: 0 to %.0f m above ground\n', H_scene);

%% =====================================================================
%  STEP 3: SIMULATION TIME
%  =====================================================================
sim_duration = 30;    % seconds
update_rate  = 20;    % Hz
dt           = 1 / update_rate;

%% =====================================================================
%  STEP 4: BUILD uavScenario, MESHES, AND PLATFORMS
%  =====================================================================
fprintf('Building scenario...\n');

scene = uavScenario( ...
    'UpdateRate',        update_rate, ...
    'StopTime',          sim_duration, ...
    'ReferenceLocation', [32.7267, -97.1289, 0]);

% Ground plane: thin slab z=-0.5 to 0
addMesh(scene, 'Polygon', ...
    {[0 0; Lx 0; Lx Ly; 0 Ly], [-0.5, 0]}, [0.72 0.78 0.68]);

% Sensing disc: flat ring at ego altitude (z = pos_ego_n(3))
% 'Cylinder' args: {[cx cy cz_base], [z_bot z_top], r} — not available in all
% versions. Use a thin flat polygon ring instead.
n_ring  = 72;
th      = linspace(0, 2*pi*(1-1/n_ring), n_ring)';
ro      = Rs;
ri      = Rs - 6;
outer_v = ro * [cos(th), sin(th)] + pos_ego_n(1:2);
inner_v = ri * [cos(th), sin(th)] + pos_ego_n(1:2);
ring_v  = [outer_v; flipud(inner_v)];
z_disc  = pos_ego_n(3);
addMesh(scene, 'Polygon', {ring_v, [z_disc-1, z_disc+1]}, [0.15 0.50 0.90]);

% --- Ego UAV: no Trajectory — we use move() each step ---
ego_plat = uavPlatform('UAV1', scene, ...
    'ReferenceFrame',  'ENU', ...
    'InitialPosition', pos_ego_n, ...
    'InitialVelocity', vel_ego_n);
updateMesh(ego_plat, 'quadrotor', {18}, [1 0 0], eul2tform([0 0 pi]));

% --- Neighbor UAVs ---
nb_colors = lines(num_neighbors);
nb_plats  = cell(num_neighbors,1);
for j = 1:num_neighbors
    pname = sprintf('UAV%d', j+1);
    nb_plats{j} = uavPlatform(pname, scene, ...
        'ReferenceFrame',  'ENU', ...
        'InitialPosition', nb_pos_n(j,:), ...
        'InitialVelocity', nb_vel_n(j,:));
    updateMesh(nb_plats{j}, 'quadrotor', {14}, min(nb_colors(j,:),1), ...
        eul2tform([0 0 pi]));
end

fprintf('  %d platforms registered.\n', 1 + num_neighbors);

%% =====================================================================
%  STEP 5: OPEN FIGURE AND CONFIGURE AXES
%  =====================================================================
fprintf('Opening 3D viewer...\n');

fig3d = figure( ...
    'Name',     'OTFS-ISAC  |  Live UAV Scenario  |  UAV Toolbox v3', ...
    'Color',    'w', ...
    'Position', [30 30 1300 800]);

[ax3d, ~] = show3D(scene);

% White background, black axis text, visible grey grid
fig3d.Color      = 'w';
ax3d.Color       = [0.95 0.96 0.97];
ax3d.XColor      = 'k';   ax3d.YColor = 'k';   ax3d.ZColor = 'k';
ax3d.GridColor   = [0.50 0.50 0.50];
ax3d.GridAlpha   = 0.55;
ax3d.FontSize    = 11;
ax3d.LineWidth   = 0.8;

% Axis limits — manual, NOT axis equal
% Z: give 3× vertical exaggeration so altitude differences are clearly visible
xlim(ax3d, [0,   Lx]);
ylim(ax3d, [0,   Ly]);
zlim(ax3d, [-5,  H_scene * 3]);
view(ax3d, 45, 30);
grid(ax3d, 'on');
box(ax3d,  'on');

xlabel(ax3d, 'X [m]',                   'FontSize',12,'FontWeight','bold','Color','k');
ylabel(ax3d, 'Y [m]',                   'FontSize',12,'FontWeight','bold','Color','k');
zlabel(ax3d, 'Height above ground [m]', 'FontSize',11,'FontWeight','bold','Color','k');
title(ax3d, ...
    {'\bf OTFS-ISAC Multi-UAV Live Scenario  (MATLAB UAV Toolbox)', ...
     sprintf('Rs = %d m  |  %d neighbors  |  %d\\times%d m corridor  |  altitude %d-%d m', ...
             Rs, num_neighbors, Lx, Ly, hmin, hmax)}, ...
    'FontSize',11, 'Color','k', 'FontWeight','normal');

%% =====================================================================
%  STEP 6: STATIC SCENE ANNOTATIONS
%  =====================================================================
hold(ax3d, 'on');

% Dashed rectangle at floor of flight band (z=0 above ground)
bx = [0 Lx Lx 0 0];  by = [0 0 Ly Ly 0];
plot3(ax3d, bx, by, zeros(1,5), '--', 'Color',[0.55 0.55 0.55], 'LineWidth',0.9);
% Dashed rectangle at ceiling of flight band
plot3(ax3d, bx, by, H_scene*ones(1,5), '--', 'Color',[0.55 0.55 0.55], 'LineWidth',0.9);
% Corner pillars
corners = [0 0; Lx 0; Lx Ly; 0 Ly];
for ci = 1:4
    plot3(ax3d, corners(ci,1)*[1 1], corners(ci,2)*[1 1], [0 H_scene], ...
        ':', 'Color',[0.72 0.72 0.72], 'LineWidth',0.7);
end

% Flight band label
text(ax3d, Lx+15, Ly*0.5, H_scene*0.5, ...
    sprintf('Flight band\n%d - %d m alt.', hmin, hmax), ...
    'FontSize',8,'Color',[0.4 0.4 0.4],'FontAngle','italic');

% Sensing radius label
text(ax3d, pos_ego_n(1)+Rs*0.65, pos_ego_n(2)+Rs*0.65, pos_ego_n(3)+10, ...
    sprintf(' Rs = %d m ', Rs), ...
    'FontSize',9,'FontWeight','bold','Color','k', ...
    'BackgroundColor',[0.82 0.92 1.0],'EdgeColor',[0.15 0.50 0.90],'Margin',3);

%% =====================================================================
%  STEP 7: DYNAMIC PLOT OBJECTS (trails + labels)
%  =====================================================================

% --- Ego trail ---
ego_trail   = plot3(ax3d, pos_ego_n(1), pos_ego_n(2), pos_ego_n(3), ...
    '-', 'Color',[0.85 0.10 0.10], 'LineWidth',2.5);
ego_trail_x = pos_ego_n(1);
ego_trail_y = pos_ego_n(2);
ego_trail_z = pos_ego_n(3);

% --- Neighbor trails ---
nb_trails = gobjects(num_neighbors,1);
nb_tx = cell(num_neighbors,1);
nb_ty = cell(num_neighbors,1);
nb_tz = cell(num_neighbors,1);
for j = 1:num_neighbors
    nb_trails(j) = plot3(ax3d, nb_pos_n(j,1), nb_pos_n(j,2), nb_pos_n(j,3), ...
        '-', 'Color', min(nb_colors(j,:),1), 'LineWidth',2.0);
    nb_tx{j} = nb_pos_n(j,1);
    nb_ty{j} = nb_pos_n(j,2);
    nb_tz{j} = nb_pos_n(j,3);
end

% --- UAV labels (white box, coloured border) ---
ego_lbl = text(ax3d, pos_ego_n(1)+20, pos_ego_n(2)+20, pos_ego_n(3)+15, ...
    ' UAV1  (ego) ', ...
    'FontSize',9,'FontWeight','bold','Color','k', ...
    'BackgroundColor','w','EdgeColor',[0.85 0.10 0.10],'Margin',3);

nb_lbls = gobjects(num_neighbors,1);
for j = 1:num_neighbors
    nb_lbls(j) = text(ax3d, ...
        nb_pos_n(j,1)+20, nb_pos_n(j,2)+20, nb_pos_n(j,3)+15, ...
        sprintf(' UAV%d | R=%.0fm | vr=%.1fm/s ', j+1, ranges_m(j), radial_v_ms(j)), ...
        'FontSize',8,'FontWeight','bold','Color','k', ...
        'BackgroundColor','w', ...
        'EdgeColor', min(nb_colors(j,:),1), 'Margin',3);
end

% --- Timestamp (fixed screen position, updated each step) ---
ts_lbl = text(ax3d, Lx*0.03, Ly*0.04, H_scene*2.7, ' t = 0.0 s ', ...
    'FontSize',13,'FontWeight','bold','Color','k', ...
    'BackgroundColor','y','EdgeColor','k','Margin',5);

hold(ax3d, 'off');

%% =====================================================================
%  STEP 8: REAL-TIME ANIMATION LOOP
%  =====================================================================
%  PATTERN:
%    setup(scene)        — arm the clock
%    while advance(scene)— step by 1/UpdateRate seconds each call
%      move(plat, state) — push each UAV to its new position
%      updateSensors     — required before show3D
%      show3D FastUpdate — re-render mesh positions only (fast)
%      set trail XYZ     — grow the trail line
%      drawnow limitrate — flush to screen without blocking
%    end
%
%  move() state vector (1x16):
%    [position(1x3), velocity(1x3), acceleration(1x3),
%     quaternion(1x4 [w x y z]), angularVelocity(1x3)]

fprintf('\n=== Live animation started ===\n');
fprintf('    Rotate / zoom with mouse.  Close window to stop early.\n\n');

q_id = [1 0 0 0];    % identity quaternion — no body rotation
setup(scene);
step_count = 0;

while advance(scene)

    step_count = step_count + 1;
    t_now      = step_count * dt;

    % ---- Move each platform: p(t) = p0 + v * t --------------------
    ep = pos_ego_n + vel_ego_n * t_now;
    move(ego_plat, [ep, vel_ego_n, 0 0 0, q_id, 0 0 0]);

    for j = 1:num_neighbors
        np = nb_pos_n(j,:) + nb_vel_n(j,:) * t_now;
        move(nb_plats{j}, [np, nb_vel_n(j,:), 0 0 0, q_id, 0 0 0]);
    end

    updateSensors(scene);

    % ---- Render drone mesh positions (fast, no full redraw) ---------
    show3D(scene, 'Parent', ax3d, 'FastUpdate', true);

    % ---- Grow ego trail ---------------------------------------------
    ego_trail_x(end+1) = ep(1);   %#ok<AGROW>
    ego_trail_y(end+1) = ep(2);   %#ok<AGROW>
    ego_trail_z(end+1) = ep(3);   %#ok<AGROW>
    set(ego_trail, 'XData',ego_trail_x,'YData',ego_trail_y,'ZData',ego_trail_z);
    ego_lbl.Position = [ep(1)+20, ep(2)+20, ep(3)+15];

    % ---- Grow neighbor trails ---------------------------------------
    for j = 1:num_neighbors
        np = nb_pos_n(j,:) + nb_vel_n(j,:) * t_now;
        nb_tx{j}(end+1) = np(1);  %#ok<AGROW>
        nb_ty{j}(end+1) = np(2);  %#ok<AGROW>
        nb_tz{j}(end+1) = np(3);  %#ok<AGROW>
        set(nb_trails(j), 'XData',nb_tx{j},'YData',nb_ty{j},'ZData',nb_tz{j});
        nb_lbls(j).Position = [np(1)+20, np(2)+20, np(3)+15];
    end

    % ---- Timestamp --------------------------------------------------
    ts_lbl.String = sprintf(' t = %.1f s ', t_now);

    drawnow limitrate;

    if ~ishandle(fig3d)
        fprintf('Window closed — stopped at t=%.1f s\n', t_now);
        break;
    end
end

fprintf('\n=== Complete (t = %.1f s) ===\n', step_count * dt);
fprintf('Figure stays open — rotate and zoom freely.\n');