%% ============================================================
%  PART 5 — 3D reconstruction of a diagonal arc (camera reference)
%
%  Homework point 5:
%    "Using the results of the previous points, choose one of the diagonal arcs
%     and compute the 3D coordinates of a dozen of its points (e.g., wrt a camera reference)."
%
%  What this script does (high level):
%   1) Loads K, v_axis, H_E (and H = inv(H_E)) from calibration_K.mat (Part 4 output).
%   2) Uses H and K to recover the pose of the rectified plane π (a vertical plane
%      perpendicular to the cylinder axis) in the camera frame: x ~ K [r1 r2 t] Xπ.
%   3) Uses the perpendicular-arc samples (arc_perp.mat -> arc_pts in IMAGE coords),
%      rectifies them with H_E to Euclidean plane coords, fits a circle in that plane,
%      and lifts that circle to 3D in camera coordinates.
%   4) Builds the cylinder: axis direction from v_axis and K, axis line passing through
%      the 3D circle center, and radius from the 3D circle radius.
%   5) Chooses one diagonal arc (arc_a2 by default if present), samples 12 points along it,
%      and for each image point intersects its back-projected ray with the cylinder.
%   6) Plots the result like your expected figure: cylinder + axis + reconstructed 3D arc.
%
%  Notes / assumptions:
%   - This reconstruction is in the camera coordinate frame (C at origin).
%   - Overall global scale is the one implied by the plane rectification; it is generally
%     defined up to a similarity (especially scale) unless you fix it with an external metric.
%
%  Required files (should already exist in your folder):
%   - calibration_K.mat    (from hmw_4_calibration.m)
%   - arc_perp.mat         (from hmw_3_1_compute_perp_arc_from_ab.m)
%   - arc_a.mat / arc_a2.mat / arc_b.mat (clicked diagonal arcs)
%
%  Output:
%   - arc3d_pts (Nx3, N≈12) in workspace
%   - saves: arc3d_points.mat
%% ============================================================

close all; clear; clc;

%% --- User options ---
arc_choice = 'a';           % 'a' (default), 'a2', or 'b'
N_out = 12;                 % number of 3D points to compute on the chosen diagonal arc
plot_cylinder_mesh = true;  % visual cylinder surface
mesh_len = 1.6;             % cylinder length shown along the axis (in the same scale as reconstruction)
axis_plot_len = 1.0;        % length of the plotted axis segment (purely for visualization)
plot_arc_b = true;          % also reconstruct + plot arc_b (should intersect arc_a at Nij)
use_nodal_point_file = false; % if true, use nodal_point.mat instead of auto intersection
prefer_upper_half = true;   % choose the ray-cylinder intersection whose radial offset is "upper" wrt v_vertical

%% 0) Load previous results
assert(exist('calibration_K.mat','file')==2, 'Missing calibration_K.mat. Run hmw_4_calibration.m first.');
S = load('calibration_K.mat', 'K', 'H_E', 'H', 'v_axis', 'v_vertical');
K = double(S.K);
H_E = double(S.H_E);
if isfield(S,'H')
    H = double(S.H);
else
    H = inv(H_E);
end
v_axis = double(S.v_axis(:));
v_vertical = [];
if isfield(S,'v_vertical')
    v_vertical = double(S.v_vertical(:));
end

assert(isequal(size(K),[3 3]) && isequal(size(H_E),[3 3]) && isequal(size(H),[3 3]), 'K/H/H_E must be 3x3.');
assert(numel(v_axis)==3, 'v_axis must be a 3-vector.');

assert(exist('arc_perp.mat','file')==2, 'Missing arc_perp.mat. Run hmw_3_1_compute_perp_arc_from_ab.m first.');
Sarc = load('arc_perp.mat');
if isfield(Sarc,'arc_pts')
    arc_perp_img = double(Sarc.arc_pts);
elseif isfield(Sarc,'arc_perp_pts')
    arc_perp_img = double(Sarc.arc_perp_pts);
else
    error('arc_perp.mat does not contain arc_pts or arc_perp_pts.');
end
assert(size(arc_perp_img,2)==2 && size(arc_perp_img,1)>=10, 'arc_perp points must be Nx2 with N>=10.');

diag_arc_img = load_diagonal_arc_points(arc_choice);
arc_b_img = []; %#ok<NASGU> % used only when plot_arc_b=true
if plot_arc_b
    arc_b_img = load_diagonal_arc_points('b');
end

nodal_ij_img = [];
if exist('nodal_point.mat','file') == 2
    Sn = load('nodal_point.mat');
    if isfield(Sn,'nodal_point') && isnumeric(Sn.nodal_point) && numel(Sn.nodal_point) >= 2
        nodal_ij_img = double(Sn.nodal_point(1,1:2));
    end
end
% Prefer an auto nodal point for this specific (arc_a, arc_b): their 2D polyline intersection
% This is the most consistent way to define N_ij for the chosen arcs.
nodal_ij_img_auto = [];
if plot_arc_b && ~isempty(arc_b_img)
    [nodal_ij_img_auto, okN] = polyline_intersection_point(diag_arc_img, arc_b_img);
    if okN
        if isempty(nodal_ij_img) || ~use_nodal_point_file
            nodal_ij_img = nodal_ij_img_auto;
        end
    end
end

%% 1) Recover pose of rectified plane π in camera coordinates
% H = K [r1 r2 t] (up to scale). Let A = inv(K)*H = [a1 a2 a3] = [r1 r2 t] up to scale.
A = K \ H;
a1 = A(:,1); a2 = A(:,2); a3 = A(:,3);

% scale (use average to reduce noise)
lam1 = 1 / norm(a1);
lam2 = 1 / norm(a2);
lam = 0.5 * (lam1 + lam2);
r1 = lam * a1;
r2 = lam * a2;
r3 = cross(r1, r2);

% Orthonormalize R (closest rotation)
R0 = [r1 r2 r3];
[U,~,V] = svd(R0);
R = U*V';
if det(R) < 0
    U(:,3) = -U(:,3);
    R = U*V';
end
r1 = R(:,1); r2 = R(:,2); r3 = R(:,3);
t = lam * a3;

% Plane normal in camera coords: n = r3 (since plane Z=0 in plane coords)
n_plane = r3;

%% 2) Rectify perpendicular-arc points to plane coords and fit circle
perp_h = [arc_perp_img(:,1) arc_perp_img(:,2) ones(size(arc_perp_img,1),1)]';
perp_e = H_E * perp_h;
perp_e = perp_e ./ perp_e(3,:);
Xe = perp_e(1,:).'; Ye = perp_e(2,:).';

[cx, cy, R_cyl] = fit_circle_ls(Xe, Ye);
center3 = r1*cx + r2*cy + t;  % circle center lifted to 3D; lies on cylinder axis

% ---- IMPORTANT: resolve planar pose sign ambiguity (H is up to scale) ----
% We want the reconstructed plane/circle to lie in front of the camera.
% Flipping [R|t] -> -[R|t] leaves the homography unchanged but flips depths.
if center3(3) < 0
    r1 = -r1; r2 = -r2; r3 = -r3; t = -t;
    R = -R;
    n_plane = r3;
    center3 = -center3;
end

%% 3) Cylinder axis direction in camera coordinates (from vanishing point)
% Direction of world cylinder axis in camera coords (up to scale):
axis_dir = K \ v_axis;
axis_dir = axis_dir / norm(axis_dir);

% World vertical direction in camera coords (used only to pick the correct cylinder side)
vert_dir = [];
if ~isempty(v_vertical)
    vert_dir = K \ v_vertical;
    vert_dir = vert_dir / norm(vert_dir);
end

%% 4) Choose ~12 points on diagonal arc in IMAGE, back-project and intersect with cylinder
[xS, yS] = sample_spline_by_arclen(diag_arc_img, N_out);
u = [xS(:) yS(:) ones(N_out,1)].';

arc3d_pts = nan(N_out, 3);
ok = false(N_out,1);

P = eye(3) - axis_dir*axis_dir.'; % projector onto plane perpendicular to axis

for i = 1:N_out
    dir = K \ u(:,i);
    dir = dir / norm(dir);

    % Solve ||P*(s*dir - center3)||^2 = R_cyl^2
    Ad = dir.' * P * dir;
    Bd = -2 * (center3.' * P * dir);
    Cd = (center3.' * P * center3) - R_cyl^2;

    disc = Bd^2 - 4*Ad*Cd;
    if ~(isfinite(disc) && disc >= 0 && abs(Ad) > 1e-12)
        continue;
    end

    s1 = (-Bd - sqrt(disc)) / (2*Ad);
    s2 = (-Bd + sqrt(disc)) / (2*Ad);

    s = choose_cylinder_intersection_s(s1, s2, dir, center3, axis_dir, vert_dir, prefer_upper_half);
    if isempty(s) || ~isfinite(s)
        continue;
    end

    X = s * dir;
    arc3d_pts(i,:) = X.';
    ok(i) = true;
end

arc3d_pts = arc3d_pts(ok,:);

% Optional: also reconstruct arc_b
arcB3d_pts = [];
if plot_arc_b && ~isempty(arc_b_img)
    [xB, yB] = sample_spline_by_arclen(arc_b_img, N_out);
    uB = [xB(:) yB(:) ones(N_out,1)].';
    arcB3d = nan(N_out, 3);
    okB = false(N_out,1);
    for i = 1:N_out
        dir = K \ uB(:,i);
        dir = dir / norm(dir);
        Ad = dir.' * P * dir;
        Bd = -2 * (center3.' * P * dir);
        Cd = (center3.' * P * center3) - R_cyl^2;
        disc = Bd^2 - 4*Ad*Cd;
        if ~(isfinite(disc) && disc >= 0 && abs(Ad) > 1e-12)
            continue;
        end
        s1 = (-Bd - sqrt(disc)) / (2*Ad);
        s2 = (-Bd + sqrt(disc)) / (2*Ad);
        s = choose_cylinder_intersection_s(s1, s2, dir, center3, axis_dir, vert_dir, prefer_upper_half);
        if isempty(s) || ~isfinite(s), continue; end
        arcB3d(i,:) = (s * dir).';
        okB(i) = true;
    end
    arcB3d_pts = arcB3d(okB,:);
end

% Optional: reconstruct nodal point Nij (if provided)
nodal3d = [];
if ~isempty(nodal_ij_img)
    uN = [nodal_ij_img(:); 1];
    dir = K \ uN;
    dir = dir / norm(dir);
    Ad = dir.' * P * dir;
    Bd = -2 * (center3.' * P * dir);
    Cd = (center3.' * P * center3) - R_cyl^2;
    disc = Bd^2 - 4*Ad*Cd;
    if isfinite(disc) && disc >= 0 && abs(Ad) > 1e-12
        s1 = (-Bd - sqrt(disc)) / (2*Ad);
        s2 = (-Bd + sqrt(disc)) / (2*Ad);
        s = choose_cylinder_intersection_s(s1, s2, dir, center3, axis_dir, vert_dir, prefer_upper_half);
        if ~isempty(s) && isfinite(s)
            nodal3d = (s * dir);
        end
    end
end

% NOTE:
% Do NOT translate the whole reconstruction to "force" a plane through Nij.
% A cylinder has a circular cross-section at any station along its axis, so we
% will instead choose (for plotting) the cross-section plane that passes through
% Nij without changing the 3D reconstruction.

fprintf('\n=== Part 5: 3D reconstruction (camera frame) ===\n');
fprintf('Recovered %d/%d valid ray-cylinder intersections.\n', size(arc3d_pts,1), N_out);
fprintf('Cylinder radius (in current scale): R = %.6f\n', R_cyl);
if plot_arc_b
    fprintf('Arc B: recovered %d/%d valid intersections.\n', size(arcB3d_pts,1), N_out);
end

%% 4b) Sanity checks (reprojection + cylinder residuals)
% Reprojection: since points are found by intersecting the ray back-projected
% from u, we should get u back (up to numerical noise).
[uA_px, zA] = project_points(K, arc3d_pts);
uA_ref = u(1:2, ok).';
reprojA = hypot(uA_px(:,1)-uA_ref(:,1), uA_px(:,2)-uA_ref(:,2));
fprintf('Reproj Arc A: RMS=%.3e px, max=%.3e px, min depth=%.3e\n', ...
    rms(reprojA), max(reprojA), min(zA));

if ~isempty(arcB3d_pts)
    [uB_px, zB] = project_points(K, arcB3d_pts);
    uB_ref = uB(1:2, okB).';
    reprojB = hypot(uB_px(:,1)-uB_ref(:,1), uB_px(:,2)-uB_ref(:,2));
    fprintf('Reproj Arc B: RMS=%.3e px, max=%.3e px, min depth=%.3e\n', ...
        rms(reprojB), max(reprojB), min(zB));
end

% Cylinder residuals: |dist_to_axis - R|
axis_point3 = center3; % any point on the axis line works
resA = cylinder_residuals(arc3d_pts, axis_point3, axis_dir, R_cyl);
fprintf('Cylinder residual Arc A: RMS=%.3e, max=%.3e\n', rms(resA), max(abs(resA)));
if ~isempty(arcB3d_pts)
    resB = cylinder_residuals(arcB3d_pts, axis_point3, axis_dir, R_cyl);
    fprintf('Cylinder residual Arc B: RMS=%.3e, max=%.3e\n', rms(resB), max(abs(resB)));
end

if ~isempty(nodal3d)
    nij_res = cylinder_residuals(nodal3d.', axis_point3, axis_dir, R_cyl);
    fprintf('Nij: cylinder residual |dist-R| = %.3e\n', abs(nij_res));
end

%% Part 6 helper: cylinder axis localization in the camera frame
% Axis line in camera coordinates:  L(λ) = C0 + λ * a
a = axis_dir(:) / norm(axis_dir);
C0 = axis_point3(:);
lambda0 = - (a.' * C0);         % closest point to camera center (origin)
X0 = C0 + lambda0 * a;          % foot of perpendicular from camera to axis
dist_cam_to_axis = norm(X0);    % distance from camera center to axis line

fprintf('\n=== Part 6: Cylinder axis localization (camera frame) ===\n');
fprintf('Axis direction a (unit) = [%.6f, %.6f, %.6f]^T\n', a(1), a(2), a(3));
fprintf('Point on axis C0        = [%.6f, %.6f, %.6f]^T\n', C0(1), C0(2), C0(3));
fprintf('Axis line: X(lambda) = C0 + lambda * a\n');
fprintf('Closest point to camera X0 = [%.6f, %.6f, %.6f]^T (lambda0=%.6f)\n', X0(1), X0(2), X0(3), lambda0);
fprintf('Distance camera->axis = %.6f\n', dist_cam_to_axis);

%% Part 6b: Camera pose relative to the object (define a cylinder/object frame)
% To talk about a "pose" we must define an object reference frame.
% We define the CYLINDER frame {O} as:
%   - Origin: C0 (a point on the cylinder axis)
%   - X_O: cylinder axis direction a
%   - Z_O: world vertical direction (back-projected from v_vertical) orthogonalized wrt X_O
%   - Y_O: completes right-handed frame (Y_O = Z_O x X_O)
%
% With this choice, object->camera transform is:
%   X_cam = R_co * X_obj + t_co
% where R_co = [X_O Y_O Z_O] (columns in camera coords), t_co = C0.
% The camera pose in object coords is the inverse:
%   R_oc = R_co^T,  t_oc = -R_co^T * t_co

if ~isempty(vert_dir)
    zO = vert_dir(:) / norm(vert_dir);
    % orthogonalize vertical to the axis
    zO = zO - (a.' * zO) * a;
    if norm(zO) > 1e-9
        zO = zO / norm(zO);
        yO = cross(zO, a);
        if norm(yO) > 1e-9
            yO = yO / norm(yO);
            R_co = [a, yO, zO];
            t_co = C0;

            R_oc = R_co.';
            t_oc = -R_oc * t_co;

            fprintf('\n=== Part 6b: Camera pose relative to cylinder frame {O} ===\n');
            fprintf('Definition of {O}: origin=C0, X=axis, Z=vertical, Y=ZxX\n');
            fprintf('Object->Camera: X_cam = R_co * X_obj + t_co\n');
            fprintf('R_co =\n'); disp(R_co);
            fprintf('t_co = [%.6f, %.6f, %.6f]^T\n', t_co(1), t_co(2), t_co(3));
            fprintf('Camera->Object: X_obj = R_oc * X_cam + t_oc\n');
            fprintf('R_oc = R_co^T =\n'); disp(R_oc);
            fprintf('t_oc = [%.6f, %.6f, %.6f]^T\n', t_oc(1), t_oc(2), t_oc(3));
        else
            warning('Could not build object frame (vertical nearly collinear with axis).');
        end
    else
        warning('Could not build object frame (vertical nearly collinear with axis).');
    end
else
    warning('v_vertical not available; cannot define a unique cylinder object frame for camera pose.');
end

save('arc3d_points.mat', 'arc3d_pts', 'arcB3d_pts', 'nodal3d', 'axis_dir', 'center3', 'R_cyl', 'K', 'H_E', 'H', 'R', 't', 'n_plane');
fprintf('Saved: arc3d_points.mat\n');

%% 5) Plot (expected-style visualization)
figure('Name','3D Reconstruction'); hold on; grid on; axis equal;
title('3D Reconstruction (camera frame): cylinder + diagonal arc');
xlabel('X'); ylabel('Y'); zlabel('Z');

% Camera at origin + axes
hCam = plot3(0,0,0,'kd','MarkerSize',7,'MarkerFaceColor','k','MarkerEdgeColor','k');
colX = [0.15 0.15 0.15];
colY = [0.30 0.30 0.30];
colZ = [0.45 0.45 0.45];
quiver3(0,0,0, 1,0,0, 0, 'Color', colX, 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
quiver3(0,0,0, 0,1,0, 0, 'Color', colY, 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
quiver3(0,0,0, 0,0,1, 0, 'Color', colZ, 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
text(1,0,0,'X','Color',colX); text(0,1,0,'Y','Color',colY); text(0,0,1,'Z','Color',colZ);

% Choose a cross-section station for visualization:
% If Nij exists, show the cross-section plane through Nij (π_ij) by centering the
% displayed circle on the closest point on the axis to Nij. This does NOT translate
% the reconstruction; it just chooses which cross-section plane to visualize.
circle_center3 = center3;
if ~isempty(nodal3d)
    circle_center3 = axis_point3 + axis_dir*(axis_dir.'*(nodal3d - axis_point3));
end

% Axis line (show segment)
s_axis = linspace(-axis_plot_len/2, axis_plot_len/2, 50);
axis_pts3 = circle_center3.' + s_axis(:) .* axis_dir.';
hAxis = plot3(axis_pts3(:,1), axis_pts3(:,2), axis_pts3(:,3), 'k-', 'LineWidth', 1.6);
text(circle_center3(1), circle_center3(2), circle_center3(3), 'Axis', 'Color',[0 0 0], 'FontWeight','bold');

% Cross-section circle (in plane π), oriented with r1/r2 basis
th = linspace(0, 2*pi, 200);
circle3 = circle_center3 + (r1*(R_cyl*cos(th)) + r2*(R_cyl*sin(th)));
hCircle = plot3(circle3(1,:), circle3(2,:), circle3(3,:), 'Color', [1 0.85 0], 'LineWidth', 2);

% Cylinder mesh (optional)
hCyl = []; %#ok<NASGU>
if plot_cylinder_mesh
    % Build ring points for multiple s along axis
    nR = 48; nS = 40;
    thm = linspace(0, 2*pi, nR);
    sm = linspace(-mesh_len/2, mesh_len/2, nS);
    % pick an orthonormal basis (u,v) perpendicular to axis_dir
    u_perp = null(axis_dir.'); % 3x2
    u1 = u_perp(:,1); u2 = u_perp(:,2);
    Xm = zeros(nS, nR);
    Ym = zeros(nS, nR);
    Zm = zeros(nS, nR);
    for ii = 1:nS
        Cii = circle_center3 + sm(ii)*axis_dir;
        ring = Cii + R_cyl*(u1*cos(thm) + u2*sin(thm));
        Xm(ii,:) = ring(1,:);
        Ym(ii,:) = ring(2,:);
        Zm(ii,:) = ring(3,:);
    end
    hCyl = surf(Xm, Ym, Zm, ...
        'FaceAlpha', 0.10, 'EdgeAlpha', 0.04, ...
        'FaceColor', [0.80 0.80 0.80], 'EdgeColor', [0.55 0.55 0.55]);
end

% Reconstructed diagonal arc points
hArcA = [];
hArcB = [];
hNij = [];
if ~isempty(arc3d_pts)
    hArcA = plot3(arc3d_pts(:,1), arc3d_pts(:,2), arc3d_pts(:,3), 'o-', ...
        'Color', [0.85 0.10 0.10], 'LineWidth', 1.6, ...
        'MarkerFaceColor', [0.85 0.10 0.10], 'MarkerSize', 3);
end
if ~isempty(arcB3d_pts)
    hArcB = plot3(arcB3d_pts(:,1), arcB3d_pts(:,2), arcB3d_pts(:,3), 'o-', ...
        'Color', [0.10 0.65 0.10], 'LineWidth', 1.6, ...
        'MarkerFaceColor', [0.10 0.65 0.10], 'MarkerSize', 3);
end
if ~isempty(nodal3d)
    hNij = plot3(nodal3d(1), nodal3d(2), nodal3d(3), 'p', ...
        'MarkerSize', 7, 'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k');
    text(nodal3d(1), nodal3d(2), nodal3d(3), '  N_{ij}', 'Color', 'k', 'FontWeight', 'bold');
end

% Legend (use the actual plotted handles)
Lh = [hCam, hAxis, hCircle];
Ltxt = {'Camera reference','Cylinder axis','Cross-section circle'};
if ~isempty(hCyl)
    Lh(end+1) = hCyl; %#ok<AGROW>
    Ltxt{end+1} = 'Cylinder surface'; %#ok<AGROW>
end
if ~isempty(hArcA)
    Lh(end+1) = hArcA; %#ok<AGROW>
    Ltxt{end+1} = 'Arc A (3D)'; %#ok<AGROW>
end
if ~isempty(hArcB)
    Lh(end+1) = hArcB; %#ok<AGROW>
    Ltxt{end+1} = 'Arc B (3D)'; %#ok<AGROW>
end
if ~isempty(hNij)
    Lh(end+1) = hNij; %#ok<AGROW>
    Ltxt{end+1} = 'N_{ij} (3D)'; %#ok<AGROW>
end
legend(Lh, Ltxt, 'Location','best');
view(3);
hold off;

%% 6) Optional: Plot in a more intuitive "scene" frame (Axis + Vertical)
% Many people visually interpret the *plot Z axis* as "Up".
% The camera Z axis is NOT "Up" (it's the optical axis), so for an intuitive
% visualization we build a frame where:
%   X_s = cylinder axis direction (from v_axis),
%   Z_s = world vertical direction (from v_vertical)  <-- "Up" in the plot
%   Y_s = Z_s x X_s  (completes a right-handed basis).
if ~isempty(v_vertical)
    axis_s = axis_dir / norm(axis_dir);
    vert_s = (K \ v_vertical);
    vert_s = vert_s / norm(vert_s);
    % Make vertical orthogonal to axis (Gram-Schmidt)
    vert_s = vert_s - (axis_s.' * vert_s) * axis_s;
    if norm(vert_s) > 1e-9
        vert_s = vert_s / norm(vert_s);
    else
        warning('v_vertical nearly collinear with axis_dir; skipping scene-frame plot.');
        vert_s = [];
    end
    if ~isempty(vert_s)
        z_s = vert_s;                 % Up = world vertical
        y_s = cross(z_s, axis_s);     % right-handed
        if norm(y_s) < 1e-9
            warning('Could not build a stable scene frame; skipping scene-frame plot.');
            y_s = [];
        end
        if ~isempty(y_s)
            y_s = y_s / norm(y_s);

            % Choose the sign of "Up" for visualization (sign ambiguity):
            % 1) Prefer the cylinder station (circle_center3) to be ABOVE the camera:
            %       z_s^T circle_center3 > 0
            % 2) Also prefer arc A to lie on the "upper" half of the cylinder cross-section:
            %       z_s^T r_mean > 0, where r_mean is radial offset from the axis.
            %
            % This is PURELY a plot-frame sign flip; no translation is applied.
            circle_center3_local = center3;
            if exist('circle_center3','var') && ~isempty(circle_center3)
                circle_center3_local = circle_center3;
            end

            Xmean = mean(arc3d_pts, 1).';
            Xaxis_closest = center3 + axis_s * (axis_s.' * (Xmean - center3));
            rmean = Xmean - Xaxis_closest;

            score1 = z_s.' * circle_center3_local; % want positive
            score2 = z_s.' * rmean;                % want positive
            if (score1 < 0) || (score2 < 0 && score1 < 0.1*abs(score2))
                z_s = -z_s;
                y_s = -y_s; % keep right-handed with X fixed
            end

            R_cs = [axis_s, y_s, z_s]; % columns are scene axes expressed in camera coords

            % Transform camera-frame points into scene frame: X_scene = R_cs' * X_cam
            % (keep camera at origin; this is purely a rotation for visualization)
            center3_s = R_cs.' * center3;
            axis_dir_s = R_cs.' * axis_dir;
            circle3_s = R_cs.' * circle3;
            arc3d_s = (R_cs.' * arc3d_pts.').';

            figure('Name','3D Reconstruction (Axis+Vertical frame)'); hold on; grid on; axis equal;
            title('3D Reconstruction (Axis+Vertical frame): Up = v_{vertical}');
            xlabel('X_{axis}'); ylabel('Y'); zlabel('Z_{vertical}');

            hCam_s = plot3(0,0,0,'kd','MarkerSize',7,'MarkerFaceColor','k','MarkerEdgeColor','k');
            colX = [0.15 0.15 0.15];
            colY = [0.30 0.30 0.30];
            colZ = [0.45 0.45 0.45];
            quiver3(0,0,0, 1,0,0, 0, 'Color', colX, 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
            quiver3(0,0,0, 0,1,0, 0, 'Color', colY, 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
            quiver3(0,0,0, 0,0,1, 0, 'Color', colZ, 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
            text(1,0,0,'X_{axis}','Color',colX);
            text(0,1,0,'Y','Color',colY);
            text(0,0,1,'Z_{vertical}','Color',colZ);

            % Axis segment
            circle_center3_s = R_cs.' * circle_center3;
            axis_dir_s_u = axis_dir_s / norm(axis_dir_s);
            axis_pts3_s = circle_center3_s.' + s_axis(:) .* axis_dir_s_u.';
            hAxis_s = plot3(axis_pts3_s(:,1), axis_pts3_s(:,2), axis_pts3_s(:,3), 'k-', 'LineWidth', 1.6);
            hCircle_s = plot3(circle3_s(1,:), circle3_s(2,:), circle3_s(3,:), 'Color', [1 0.85 0], 'LineWidth', 2);

            % Subtle cylinder surface (optional)
            hCyl_s = []; %#ok<NASGU>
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
                hCyl_s = surf(Xm, Ym, Zm, ...
                    'FaceAlpha', 0.10, 'EdgeAlpha', 0.04, ...
                    'FaceColor', [0.80 0.80 0.80], 'EdgeColor', [0.55 0.55 0.55]);
            end

            hArcA_s = [];
            if ~isempty(arc3d_s)
                hArcA_s = plot3(arc3d_s(:,1), arc3d_s(:,2), arc3d_s(:,3), 'o-', ...
                    'Color', [0.85 0.10 0.10], 'LineWidth', 1.6, ...
                    'MarkerFaceColor', [0.85 0.10 0.10], 'MarkerSize', 3);
            end

            hArcB_s = [];
            if ~isempty(arcB3d_pts)
                arcB3d_s = (R_cs.' * arcB3d_pts.').';
                hArcB_s = plot3(arcB3d_s(:,1), arcB3d_s(:,2), arcB3d_s(:,3), 'o-', ...
                    'Color', [0.10 0.65 0.10], 'LineWidth', 1.6, ...
                    'MarkerFaceColor', [0.10 0.65 0.10], 'MarkerSize', 3);
            end

            hNij_s = [];
            if ~isempty(nodal3d)
                nodal3d_s = R_cs.' * nodal3d;
                hNij_s = plot3(nodal3d_s(1), nodal3d_s(2), nodal3d_s(3), 'p', ...
                    'MarkerSize', 7, 'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k');
                text(nodal3d_s(1), nodal3d_s(2), nodal3d_s(3), '  N_{ij}', 'Color', 'k', 'FontWeight', 'bold');
            end

            % Legend: keep it semantic (avoid quiver axes in legend)
            Lh = [hCam_s, hAxis_s, hCircle_s];
            Ltxt = {'Camera reference','Cylinder axis','Cross-section circle'};
            if ~isempty(hCyl_s)
                Lh(end+1) = hCyl_s; %#ok<AGROW>
                Ltxt{end+1} = 'Cylinder surface'; %#ok<AGROW>
            end
            if ~isempty(hArcA_s)
                Lh(end+1) = hArcA_s; %#ok<AGROW>
                Ltxt{end+1} = 'Arc A (3D)'; %#ok<AGROW>
            end
            if ~isempty(hArcB_s)
                Lh(end+1) = hArcB_s; %#ok<AGROW>
                Ltxt{end+1} = 'Arc B (3D)'; %#ok<AGROW>
            end
            if ~isempty(hNij_s)
                Lh(end+1) = hNij_s; %#ok<AGROW>
                Ltxt{end+1} = 'N_{ij} (3D)'; %#ok<AGROW>
            end
            legend(Lh, Ltxt, 'Location','best');
            view(3);
            hold off;
        end
    end
end

%% ---- Local helpers ----
function pts = load_diagonal_arc_points(choice)
    % Load one of the diagonal arc point sets (Nx2).
    switch lower(strtrim(choice))
        case 'a'
            cand = {'arc_a.mat','arc_a2.mat','arc_b.mat'};
        case 'a2'
            cand = {'arc_a2.mat','arc_a.mat','arc_b.mat'};
        case 'b'
            cand = {'arc_b.mat','arc_a.mat','arc_a2.mat'};
        otherwise
            error('Unknown arc_choice: %s (use ''a'',''a2'',''b'')', choice);
    end
    for k = 1:numel(cand)
        f = cand{k};
        if exist(f,'file') ~= 2, continue; end
        pts = load_arc_points_auto(f);
        fprintf('Using diagonal arc from %s (N=%d)\n', f, size(pts,1));
        return;
    end
    error('Could not find any diagonal arc file among: %s', strjoin(cand, ', '));
end

function pts = load_arc_points_auto(matfile)
    S = load(matfile);
    f = fieldnames(S);
    best = [];
    bestScore = -inf;
    for i = 1:numel(f)
        v = S.(f{i});
        if ~isnumeric(v) || ~ismatrix(v), continue; end
        [r,c] = size(v);
        cand = [];
        if c >= 2 && r >= 6
            cand = v(:,1:2);
        elseif r >= 2 && c >= 6
            cand = v(1:2,:).';
        end
        if isempty(cand), continue; end
        cand = double(cand);
        cand = cand(all(isfinite(cand),2),:);
        if size(cand,1) < 6, continue; end
        score = size(cand,1);
        if score > bestScore
            bestScore = score;
            best = cand;
        end
    end
    if isempty(best)
        error('Could not find a usable Nx2 point set inside %s', matfile);
    end
    pts = best;
end

function [xs, ys] = sample_spline_by_arclen(pts, N)
    x = pts(:,1); y = pts(:,2);
    ds = hypot(diff(x), diff(y));
    s = [0; cumsum(ds)];
    if s(end) < 1e-9
        error('Degenerate arc point set (near-zero length).');
    end
    t = s / s(end);
    tq = linspace(0,1,N);
    xs = interp1(t, x, tq, 'pchip');
    ys = interp1(t, y, tq, 'pchip');
end

function [cx, cy, r] = fit_circle_ls(x, y)
    % Algebraic LS circle fit:
    % x^2 + y^2 + A x + B y + C = 0
    x = x(:); y = y(:);
    M = [x, y, ones(size(x))];
    b = -(x.^2 + y.^2);
    p = M \ b;
    A = p(1); B = p(2); C = p(3);
    cx = -A/2;
    cy = -B/2;
    r2 = cx^2 + cy^2 - C;
    r = sqrt(max(r2, 0));
end

function [uv, depth] = project_points(K, X)
% Project 3D points in camera frame to pixel coords using K.
% X: Nx3, uv: Nx2, depth: Nx1 (camera Z).
    X = double(X);
    if isempty(X)
        uv = zeros(0,2);
        depth = zeros(0,1);
        return;
    end
    xh = (K * X.').';
    uv = xh(:,1:2) ./ xh(:,3);
    depth = X(:,3);
end

function r = cylinder_residuals(X, axis_point3, axis_dir, R)
% r_i = dist_to_axis(X_i) - R, where dist_to_axis is Euclidean distance to the axis line.
% X: Nx3 (or 1x3)
    X = double(X);
    if isempty(X)
        r = zeros(0,1);
        return;
    end
    if size(X,2) ~= 3
        X = X.'; % allow 3xN
        X = X.';
    end
    a = axis_dir(:) / norm(axis_dir);
    C = axis_point3(:);
    Pp = eye(3) - a*a.';
    v = (X.' - C);
    d = sqrt(sum((Pp*v).^2, 1)).';
    r = d - R;
end

function s = choose_cylinder_intersection_s(s1, s2, ray_dir, axis_point3, axis_dir, vert_dir, prefer_upper)
% Choose between the two ray-cylinder intersection parameters.
% If prefer_upper and vert_dir is available, choose the solution whose radial offset
% from the axis has the largest dot with vert_dir (i.e., "upper" half).
    s = [];
    cand = [s1 s2];
    cand = cand(isfinite(cand) & cand > 1e-6);
    if isempty(cand)
        return;
    end
    if numel(cand) == 1 || isempty(vert_dir)
        s = min(cand); % default: closest positive
        return;
    end
    a = axis_dir(:) / norm(axis_dir);
    v = vert_dir(:) / norm(vert_dir);
    C = axis_point3(:);
    d = ray_dir(:) / norm(ray_dir);
    scores = zeros(numel(cand),1);
    for k = 1:numel(cand)
        X = cand(k) * d;
        Xax = C + a * (a.' * (X - C));
        r = X - Xax; % radial offset
        scores(k) = v.' * r;
    end
    if prefer_upper
        [~, idx] = max(scores);
    else
        [~, idx] = min(scores);
    end
    s = cand(idx);
end

function [p, ok] = polyline_intersection_point(A, B)
% Return one intersection point between polylines A and B (Nx2, Mx2).
% If multiple intersections exist, returns the first found.
    ok = false;
    p = [];
    A = double(A); B = double(B);
    for i = 1:size(A,1)-1
        p1 = A(i,:); p2 = A(i+1,:);
        for j = 1:size(B,1)-1
            q1 = B(j,:); q2 = B(j+1,:);
            [x, hit] = seg_intersect_2d(p1,p2,q1,q2);
            if hit
                p = x;
                ok = true;
                return;
            end
        end
    end
end

function [x, hit] = seg_intersect_2d(p1,p2,q1,q2)
% Segment intersection in 2D using cross products.
    hit = false;
    x = [NaN NaN];
    p1 = p1(:); p2 = p2(:); q1 = q1(:); q2 = q2(:);
    r = p2 - p1;
    s = q2 - q1;
    rxs = r(1)*s(2) - r(2)*s(1);
    qp = q1 - p1;
    if abs(rxs) < 1e-12
        return;
    end
    t = (qp(1)*s(2) - qp(2)*s(1)) / rxs;
    u = (qp(1)*r(2) - qp(2)*r(1)) / rxs;
    if t >= 0 && t <= 1 && u >= 0 && u <= 1
        xi = p1 + t*r;
        x = [xi(1) xi(2)];
        hit = true;
    end
end


