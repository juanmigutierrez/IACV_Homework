%% PART 5/6 — Plot only
% Loads arc3d_points.mat and creates:
%  1) 3D Reconstruction (camera frame)
%  2) 3D Reconstruction (Axis+Vertical frame): Up = v_{vertical}

close all; clear; clc;

%% Options
plot_cylinder_mesh = true;
mesh_len = 1.6;
axis_plot_len = 1.0;

S = load('arc3d_points.mat');

arc3d_pts = S.arc3d_pts;
arcB3d_pts = S.arcB3d_pts;
nodal3d = S.nodal3d;
axis_dir = S.axis_dir(:) / norm(S.axis_dir);
center3 = S.center3(:);
R_cyl = S.R_cyl;
K = S.K;
R = S.R;
v_vertical = [];
if isfield(S,'v_vertical'), v_vertical = S.v_vertical(:); end

r1 = R(:,1); r2 = R(:,2);
axis_point3 = center3;

%% Plot 1: camera frame
figure('Name','3D Reconstruction'); hold on; grid on; axis equal;
title('3D Reconstruction (camera frame): cylinder + diagonal arc');
xlabel('X'); ylabel('Y'); zlabel('Z');

plot3(0,0,0,'kd','MarkerSize',7,'MarkerFaceColor','k','MarkerEdgeColor','k');
quiver3(0,0,0, 1,0,0, 0, 'Color', [0.15 0.15 0.15], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
quiver3(0,0,0, 0,1,0, 0, 'Color', [0.30 0.30 0.30], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
quiver3(0,0,0, 0,0,1, 0, 'Color', [0.45 0.45 0.45], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);

circle_center3 = center3;
if numel(nodal3d) > 0
    circle_center3 = axis_point3 + axis_dir*(axis_dir.'*(nodal3d - axis_point3));
end

s_axis = linspace(-axis_plot_len/2, axis_plot_len/2, 50);
axis_pts3 = circle_center3.' + s_axis(:) .* axis_dir.';
plot3(axis_pts3(:,1), axis_pts3(:,2), axis_pts3(:,3), 'k-', 'LineWidth', 1.6);

th = linspace(0, 2*pi, 200);
circle3 = circle_center3 + (r1*(R_cyl*cos(th)) + r2*(R_cyl*sin(th)));
plot3(circle3(1,:), circle3(2,:), circle3(3,:), 'Color', [1 0.85 0], 'LineWidth', 2);

if plot_cylinder_mesh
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
    plot3(arc3d_pts(:,1), arc3d_pts(:,2), arc3d_pts(:,3), 'o-', ...
        'Color', [0.85 0.10 0.10], 'LineWidth', 1.6, ...
        'MarkerFaceColor', [0.85 0.10 0.10], 'MarkerSize', 3);
end
if size(arcB3d_pts,1) > 0
    plot3(arcB3d_pts(:,1), arcB3d_pts(:,2), arcB3d_pts(:,3), 'o-', ...
        'Color', [0.10 0.65 0.10], 'LineWidth', 1.6, ...
        'MarkerFaceColor', [0.10 0.65 0.10], 'MarkerSize', 3);
end
if numel(nodal3d) > 0
    plot3(nodal3d(1), nodal3d(2), nodal3d(3), 'p', ...
        'MarkerSize', 7, 'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k');
end

view(3);
hold off;

%% Plot 2: Axis+Vertical frame (Up = v_vertical)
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
arcB3d_s = (R_cs.' * arcB3d_pts.').';

figure('Name','3D Reconstruction (Axis+Vertical frame)'); hold on; grid on; axis equal;
title('3D Reconstruction (Axis+Vertical frame): Up = v_{vertical}');
xlabel('X_{axis}'); ylabel('Y'); zlabel('Z_{vertical}');

plot3(0,0,0,'kd','MarkerSize',7,'MarkerFaceColor','k','MarkerEdgeColor','k');
quiver3(0,0,0, 1,0,0, 0, 'Color', [0.15 0.15 0.15], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
quiver3(0,0,0, 0,1,0, 0, 'Color', [0.30 0.30 0.30], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
quiver3(0,0,0, 0,0,1, 0, 'Color', [0.45 0.45 0.45], 'LineWidth', 1.2, 'MaxHeadSize', 0.35);

circle_center3_s = R_cs.' * circle_center3;
axis_dir_s = R_cs.' * axis_dir;
axis_dir_s_u = axis_dir_s / norm(axis_dir_s);
axis_pts3_s = circle_center3_s.' + s_axis(:) .* axis_dir_s_u.';
plot3(axis_pts3_s(:,1), axis_pts3_s(:,2), axis_pts3_s(:,3), 'k-', 'LineWidth', 1.6);
plot3(circle3_s(1,:), circle3_s(2,:), circle3_s(3,:), 'Color', [1 0.85 0], 'LineWidth', 2);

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
    plot3(arc3d_s(:,1), arc3d_s(:,2), arc3d_s(:,3), 'o-', ...
        'Color', [0.85 0.10 0.10], 'LineWidth', 1.6, ...
        'MarkerFaceColor', [0.85 0.10 0.10], 'MarkerSize', 3);
end
if size(arcB3d_s,1) > 0
    plot3(arcB3d_s(:,1), arcB3d_s(:,2), arcB3d_s(:,3), 'o-', ...
        'Color', [0.10 0.65 0.10], 'LineWidth', 1.6, ...
        'MarkerFaceColor', [0.10 0.65 0.10], 'MarkerSize', 3);
end
if numel(nodal3d) > 0
    nodal3d_s = R_cs.' * nodal3d;
    plot3(nodal3d_s(1), nodal3d_s(2), nodal3d_s(3), 'p', ...
        'MarkerSize', 7, 'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k');
end

view(3);
hold off;


