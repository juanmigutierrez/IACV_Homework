%% PART 5/6 — 3D plots (camera frame + Axis+Vertical frame)
% Goal:
%   Visualize the 3D reconstruction computed by hmw_5_6_3d_arc_core.m.
%
% Input:
%   - matfiles/arc3d_points.mat (saved by the core script)
%
% Output:
%   - Figures showing:
%       1) 3D reconstruction in the camera frame (cylinder + arcs + axis)
%       2) (Optional) NN spacing visualization used for d=1 scaling
%       3) 3D reconstruction in the Axis+Vertical frame (Up = v_vertical)

close all; clear; clc;

baseDir = fileparts(mfilename('fullpath'));
matDir = fullfile(baseDir, 'matfiles');

%% 0) Options (for plotting only)
plot_cylinder_mesh = true;
mesh_len = 1.6;
axis_plot_len = 1.0;
plot_hw_spacing_viz = true;     % visualize neighbor-arc spacing used for d=1 scale (if available)
max_connectors = 20;            % how many NN connector segments to draw (to avoid clutter)

%% 1) Load 3D results from the core script
S = load(fullfile(matDir, 'arc3d_points.mat'));

arc3d_pts = S.arc3d_pts;
arcB3d_pts = S.arcB3d_pts;
arcN3d_pts = [];
if isfield(S,'arcN3d_pts'), arcN3d_pts = S.arcN3d_pts; end
nodal3d = S.nodal3d;
axis_dir = S.axis_dir(:) / norm(S.axis_dir);
center3 = S.center3(:);
R_cyl = S.R_cyl;
K = S.K;
R = S.R;
v_vertical = [];
if isfield(S,'v_vertical'), v_vertical = S.v_vertical(:); end

% New (preferred): options are stored as a single struct `opts` by the core script.
if isfield(S,'opts')
    opts = S.opts;
else
    opts = struct();
end

use_hw_spacing = false;
if isfield(opts,'use_hw_spacing')
    use_hw_spacing = opts.use_hw_spacing;
elseif isfield(S,'use_hw_spacing')
    use_hw_spacing = S.use_hw_spacing;
end
d_hw = 1;
if isfield(opts,'d_hw')
    d_hw = opts.d_hw;
elseif isfield(S,'d_hw')
    d_hw = S.d_hw;
end
scale_hw = NaN;
if isfield(S,'scale_hw'), scale_hw = S.scale_hw; end
dist_A_neighbor = NaN;
if isfield(S,'dist_A_neighbor'), dist_A_neighbor = S.dist_A_neighbor; end

r1 = R(:,1); r2 = R(:,2);
axis_point3 = center3;

%% Plot 1: 3D reconstruction in the camera frame
% This plot shows:
%   - the camera at the origin
%   - the cylinder axis + cross-section circle
%   - reconstructed 3D points on arc A (and arc B if available)
figure('Name','3D Reconstruction'); hold on; grid on; axis equal;
title('3D Reconstruction (camera frame): cylinder + diagonal arc');
xlabel('X'); ylabel('Y'); zlabel('Z');

% Camera reference (camera center + axes)
hCam = plot3(0,0,0,'kd','MarkerSize',7,'MarkerFaceColor','k','MarkerEdgeColor','k', ...
    'DisplayName','Camera reference');
quiver3(0,0,0, 1,0,0, 0, 'Color', [0.15 0.15 0.15], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
quiver3(0,0,0, 0,1,0, 0, 'Color', [0.30 0.30 0.30], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
quiver3(0,0,0, 0,0,1, 0, 'Color', [0.45 0.45 0.45], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);

circle_center3 = center3;
if numel(nodal3d) > 0
    circle_center3 = axis_point3 + axis_dir*(axis_dir.'*(nodal3d - axis_point3));
end

s_axis = linspace(-axis_plot_len/2, axis_plot_len/2, 50);
axis_pts3 = circle_center3.' + s_axis(:) .* axis_dir.';
% Cylinder axis (line)
hAxis = plot3(axis_pts3(:,1), axis_pts3(:,2), axis_pts3(:,3), 'k-', 'LineWidth', 1.6, ...
    'DisplayName','Cylinder axis');

th = linspace(0, 2*pi, 200);
circle3 = circle_center3 + (r1*(R_cyl*cos(th)) + r2*(R_cyl*sin(th)));
% Cross-section circle (kept out of legend to match requested items)
plot3(circle3(1,:), circle3(2,:), circle3(3,:), 'Color', [1 0.85 0], 'LineWidth', 2, ...
    'HandleVisibility','off');

if plot_cylinder_mesh
    % Draw a light cylinder mesh (just for visualization)
    nR = 48; nS = 40;
    thm = linspace(0, 2*pi, nR);
    sm = linspace(-mesh_len/2, mesh_len/2, nS);
    u_perp = null(axis_dir.'); % 3x2
    u1 = u_perp(:,1); u2 = u_perp(:,2);
    Xm = zeros(nS, nR); Ym = zeros(nS, nR); Zm = zeros(nS, nR);
    for ii = 1:nS
        Cii = circle_center3 + sm(ii)*axis_dir;
        ring = Cii + R_cyl*(u1*cos(thm) + u2*sin(thm));
        Xm(ii,:) = ring(1,:); Ym(ii,:) = ring(2,:); Zm(ii,:) = ring(3,:);
    end
    surf(Xm, Ym, Zm, 'FaceAlpha', 0.10, 'EdgeAlpha', 0.04, ...
        'FaceColor', [0.80 0.80 0.80], 'EdgeColor', [0.55 0.55 0.55]);
end

if size(arc3d_pts,1) > 0
    % Arc A points (camera frame)
    hArcA = plot3(arc3d_pts(:,1), arc3d_pts(:,2), arc3d_pts(:,3), 'o-', ...
        'Color', [0.85 0.10 0.10], 'LineWidth', 1.6, ...
        'MarkerFaceColor', [0.85 0.10 0.10], 'MarkerSize', 3, ...
        'DisplayName','Arc A');
end
if size(arcB3d_pts,1) > 0
    % Arc B points (camera frame)
    hArcB = plot3(arcB3d_pts(:,1), arcB3d_pts(:,2), arcB3d_pts(:,3), 'o-', ...
        'Color', [0.10 0.65 0.10], 'LineWidth', 1.6, ...
        'MarkerFaceColor', [0.10 0.65 0.10], 'MarkerSize', 3, ...
        'DisplayName','Arc B');
end
if numel(nodal3d) > 0
    % Nodal point (if available)
    plot3(nodal3d(1), nodal3d(2), nodal3d(3), 'p', ...
        'MarkerSize', 7, 'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k');
end

% Legend (requested items)
if exist('hArcA','var') && exist('hArcB','var')
    legend([hArcA hArcB hAxis hCam], 'Location','best');
else
    legend('show','Location','best');
end
view(3);
hold off;

%% Plot 1b (optional): Homework spacing visualization (nearest-neighbor connectors)
% If you enabled d=1 scaling and a neighbor arc exists, this plot shows a few
% nearest-neighbor connectors between the two reconstructed arcs.
if plot_hw_spacing_viz && use_hw_spacing && ~isempty(arcN3d_pts) && size(arc3d_pts,1) >= 2 && size(arcN3d_pts,1) >= 2
    % Always show this plot in the original camera frame (X,Y,Z) to match Plot 1.
    A = arc3d_pts;
    B = arcN3d_pts;
    frame_title = 'camera frame';
    xlab = 'X'; ylab = 'Y'; zlab = 'Z';

    [idxAB, dAB] = nn_map(A, B);
    [idxBA, dBA] = nn_map(B, A);
    d_est = 0.5*(median(dAB) + median(dBA));

    % Pick a subset of connectors (uniformly spaced indices)
    nA = size(A,1);
    take = unique(round(linspace(1, nA, min(max_connectors, nA))));

    figure('Name','HW spacing (d=1) visualization'); hold on; grid on; axis equal;
    title(sprintf('Neighbor-arc spacing via NN (%s): d̂=%.6f, s=%.6f (target d=%.3f)', ...
        frame_title, d_est, scale_hw, d_hw));
    xlabel(xlab); ylabel(ylab); zlabel(zlab);

    plot3(A(:,1), A(:,2), A(:,3), 'o-', 'Color', [0.85 0.10 0.10], 'LineWidth', 1.4, 'MarkerSize', 4, 'MarkerFaceColor', [0.85 0.10 0.10]);
    plot3(B(:,1), B(:,2), B(:,3), 'o-', 'Color', [0.10 0.35 0.95], 'LineWidth', 1.4, 'MarkerSize', 4, 'MarkerFaceColor', [0.10 0.35 0.95]);

    for k = 1:numel(take)
        i = take(k);
        j = idxAB(i);
        p = A(i,:); q = B(j,:);
        plot3([p(1) q(1)], [p(2) q(2)], [p(3) q(3)], '-', 'Color', [0.20 0.20 0.20 0.35], 'LineWidth', 1.0);
    end
    legend({'arc a (chosen)','arc a2 (neighbor)','NN connectors'}, 'Location','best');
    view(3);
    hold off;

    % Histogram of NN distances (both directions)
    figure('Name','HW spacing distances'); hold on; grid on;
    histogram(dAB, max(8, round(numel(dAB)/2)), 'FaceColor', [0.85 0.10 0.10], 'FaceAlpha', 0.35);
    histogram(dBA, max(8, round(numel(dBA)/2)), 'FaceColor', [0.10 0.35 0.95], 'FaceAlpha', 0.35);
    xline(median(dAB), '--', 'Color', [0.85 0.10 0.10], 'LineWidth', 1.4);
    xline(median(dBA), '--', 'Color', [0.10 0.35 0.95], 'LineWidth', 1.4);
    xline(d_est, 'k-', 'LineWidth', 1.6);
    xlabel('Nearest-neighbor distance (current 3D units)');
    ylabel('count');
    title(sprintf('NN distances: median(A→B)=%.6f, median(B→A)=%.6f, d̂=%.6f', median(dAB), median(dBA), d_est));
    legend({'A→B','B→A','median A→B','median B→A','d̂ (avg medians)'}, 'Location','best');
    hold off;
end

%% Plot 2: Axis+Vertical frame (Up = v_vertical)
% This is the same reconstruction, but shown in a rotated frame where:
%   X = cylinder axis direction
%   Z = world vertical direction
if numel(v_vertical) == 0
    warning('v_vertical missing in arc3d_points.mat; skipping Axis+Vertical plot.');
    return;
end

axis_s = axis_dir / norm(axis_dir);
vert_s = (K \ v_vertical);
vert_s = vert_s / norm(vert_s);
vert_s = vert_s - (axis_s.' * vert_s) * axis_s;
if norm(vert_s) < 1e-9
    warning('Scene-frame plot skipped (vertical ~ collinear with axis).');
    return;
end
z_s = vert_s / norm(vert_s);
y_s = cross(z_s, axis_s);
if norm(y_s) < 1e-9
    warning('Scene-frame plot skipped (unstable frame).');
    return;
end
y_s = y_s / norm(y_s);

Xmean = mean(arc3d_pts, 1).';
Xaxis_closest = center3 + axis_s * (axis_s.' * (Xmean - center3));
rmean = Xmean - Xaxis_closest;
if (z_s.' * circle_center3 < 0) || (z_s.' * rmean < 0)
    z_s = -z_s; y_s = -y_s;
end

R_cs = [axis_s, y_s, z_s];
circle3_s = R_cs.' * circle3;
arc3d_s = (R_cs.' * arc3d_pts.').';
arcB3d_s = [];
if ~isempty(arcB3d_pts) && size(arcB3d_pts,2) == 3
    arcB3d_s = (R_cs.' * arcB3d_pts.').';
end

figure('Name','3D Reconstruction (Axis+Vertical frame)'); hold on; grid on; axis equal;
title('3D Reconstruction (Axis+Vertical frame): Up = v_{vertical}');
xlabel('X_{axis}'); ylabel('Y'); zlabel('Z_{vertical}');

% Camera reference (camera center + axes)
hCam2 = plot3(0,0,0,'kd','MarkerSize',7,'MarkerFaceColor','k','MarkerEdgeColor','k', ...
    'DisplayName','Camera reference');
quiver3(0,0,0, 1,0,0, 0, 'Color', [0.15 0.15 0.15], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
quiver3(0,0,0, 0,1,0, 0, 'Color', [0.30 0.30 0.30], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
quiver3(0,0,0, 0,0,1, 0, 'Color', [0.45 0.45 0.45], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);

circle_center3_s = R_cs.' * circle_center3;
axis_dir_s = R_cs.' * axis_dir;
axis_dir_s_u = axis_dir_s / norm(axis_dir_s);
axis_pts3_s = circle_center3_s.' + s_axis(:) .* axis_dir_s_u.';
hAxis2 = plot3(axis_pts3_s(:,1), axis_pts3_s(:,2), axis_pts3_s(:,3), 'k-', 'LineWidth', 1.6, ...
    'DisplayName','Cylinder axis');
plot3(circle3_s(1,:), circle3_s(2,:), circle3_s(3,:), 'Color', [1 0.85 0], 'LineWidth', 2, ...
    'HandleVisibility','off');

if plot_cylinder_mesh
    nR = 48; nS = 32;
    thm = linspace(0, 2*pi, nR);
    sm = linspace(-mesh_len/2, mesh_len/2, nS);
    u_perp = null(axis_dir_s_u.'); % 3x2
    u1 = u_perp(:,1); u2 = u_perp(:,2);
    Xm = zeros(nS, nR); Ym = zeros(nS, nR); Zm = zeros(nS, nR);
    for ii = 1:nS
        Cii = circle_center3_s + sm(ii)*axis_dir_s_u;
        ring = Cii + R_cyl*(u1*cos(thm) + u2*sin(thm));
        Xm(ii,:) = ring(1,:); Ym(ii,:) = ring(2,:); Zm(ii,:) = ring(3,:);
    end
    surf(Xm, Ym, Zm, 'FaceAlpha', 0.10, 'EdgeAlpha', 0.04, ...
        'FaceColor', [0.80 0.80 0.80], 'EdgeColor', [0.55 0.55 0.55]);
end

if size(arc3d_s,1) > 0
    hArcA2 = plot3(arc3d_s(:,1), arc3d_s(:,2), arc3d_s(:,3), 'o-', ...
        'Color', [0.85 0.10 0.10], 'LineWidth', 1.6, ...
        'MarkerFaceColor', [0.85 0.10 0.10], 'MarkerSize', 3, ...
        'DisplayName','Arc A');
end
if size(arcB3d_s,1) > 0
    hArcB2 = plot3(arcB3d_s(:,1), arcB3d_s(:,2), arcB3d_s(:,3), 'o-', ...
        'Color', [0.10 0.65 0.10], 'LineWidth', 1.6, ...
        'MarkerFaceColor', [0.10 0.65 0.10], 'MarkerSize', 3, ...
        'DisplayName','Arc B');
end
if numel(nodal3d) > 0
    nodal3d_s = R_cs.' * nodal3d;
    plot3(nodal3d_s(1), nodal3d_s(2), nodal3d_s(3), 'p', ...
        'MarkerSize', 7, 'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k');
end

% Legend (requested items)
if exist('hArcA2','var') && exist('hArcB2','var')
    legend([hArcA2 hArcB2 hAxis2 hCam2], 'Location','best');
else
    legend('show','Location','best');
end
view(3);
hold off;

%% ---- Local helpers ----
function [idx, d] = nn_map(X, Y)
    %NN_MAP For each point in X, find the closest point in Y (brute force).
    % Returns:
    %   idx(i) = index of nearest neighbor of X(i,:) in Y
    %   d(i)   = distance to that neighbor
    X = double(X); Y = double(Y);
    idx = zeros(size(X,1),1);
    d = zeros(size(X,1),1);
    for i = 1:size(X,1)
        dif = Y - X(i,:);
        [d2, j] = min(sum(dif.^2, 2));
        idx(i) = j;
        d(i) = sqrt(d2);
    end
end


