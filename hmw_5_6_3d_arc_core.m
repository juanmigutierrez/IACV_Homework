%% PART 5/6 — 3D reconstruction core (no plots)
% Goal:
%   Reconstruct 3D points on a diagonal arc (family A) and localize the cylinder axis,
%   all in the camera reference frame. This script produces the numerical results that
%   are later plotted by the plotting scripts and reported in output.txt.
%
% Inputs (from matfiles/ and image):
%   - calibration_K.mat          (K, H_E, v_axis, v_vertical, optional H)
%   - perp_conic.mat             (C_img: fitted conic of the perpendicular arc)
%   - arc_a.mat, arc_a2.mat, arc_b.mat  (sampled arc polylines in image coordinates)
%   - nodal_point.mat            (optional; can also be auto-detected as A∩B)
%   - San Maurizio.jpg           (only needed by plotting scripts; not required here)
%
% Outputs (to matfiles/):
%   - arc3d_points.mat containing:
%       arc3d_pts, arcB3d_pts, arcN3d_pts  (3D points on arcs)
%       axis_dir, center3, R_cyl           (cylinder axis direction, one axis point, radius)
%       K, H_E, H, R, t, n_plane           (camera + plane pose quantities)
%       opts, scale_hw, dist_A_neighbor    (options and optional scaling info)
%
% Main steps (simple):
%   1) Load calibration (K, H_E, vanishing points) + fitted conic
%   2) Recover plane pose from homography (up to scale)
%   3) Get cylinder cross-section circle from the conic (center + radius)
%   4) Back-project arc pixels to rays and intersect with cylinder surface
%   5) Optionally fix global scale using homework spacing d=1
%   6) Print a short summary and save everything to matfiles/arc3d_points.mat

close all; clear; clc;

%% 0) Paths
baseDir = fileparts(mfilename('fullpath'));
addpath(fullfile(baseDir, 'core_functions'));
matDir = fullfile(baseDir, 'matfiles');
if exist(matDir, 'dir') ~= 7, mkdir(matDir); end

%% 1) Options (you can change these)
opts = default_opts();

%% 2) Load inputs
[K, H_E, H, v_axis, v_vertical] = load_calibration(matDir);
C_img = load_perp_conic(matDir);

diag_arc_img     = load_diagonal_arc_points(opts.arc_choice);
arc_b_img        = load_diagonal_arc_points('b');
neighbor_arc_img = try_load_diagonal_arc_points(opts.neighboring_arc_choice);

% Nodal point (intersection of two arcs). If auto intersection is available,
% we can use it instead of a manually saved nodal_point.mat.
nodal_ij_img = load_nodal_point(matDir);
[nodal_ij_img_auto, okN] = polyline_intersection_point(diag_arc_img, arc_b_img);
if okN && ~opts.use_nodal_point_file
    nodal_ij_img = nodal_ij_img_auto;
end

%% 3) Plane pose from homography (up to scale)
[R, t, n_plane, r1, r2, r3] = plane_pose_from_homography(K, H);

%% 4) Cylinder cross-section circle from conic (radius + one axis point)
% The perpendicular arc becomes a circle after Euclidean rectification, so we can
% extract its center (cx,cy) and radius R_cyl in the rectified plane coordinates.
[C_plane, cx, cy, R_cyl] = conic_to_circle_on_plane(C_img, H_E);
if opts.print_circle
    fprintf('\n=== Cross-section circle (from conic, Euclidean plane coords) ===\n');
    fprintf('  center=(%.6f, %.6f), R=%.6f\n', cx, cy, R_cyl);
end

% Lift the circle center from plane coords to a 3D point in camera coords
center3 = r1*cx + r2*cy + t;
if center3(3) < 0
    % Keep the cylinder in front of the camera (convention only).
    r1 = -r1; r2 = -r2; r3 = -r3; t = -t;
    R = -R;
    n_plane = r3;
    center3 = -center3;
end

%% 5) Cylinder axis direction (+ vertical) in camera frame
% Vanishing point -> 3D direction mapping: direction ∝ K^{-1} v, then normalize.
[axis_dir, vert_dir] = camera_directions(K, v_axis, v_vertical);
P = eye(3) - axis_dir*axis_dir.'; % projector onto plane ⟂ axis

%% 6) Ray–cylinder intersections (main reconstruction)
arc3d_pts = reconstruct_arc3d(K, diag_arc_img, opts.N_out, P, center3, R_cyl, axis_dir, vert_dir, opts.prefer_upper_half);

arcN3d_pts = [];
if opts.use_hw_spacing && ~isempty(neighbor_arc_img)
    arcN3d_pts = reconstruct_arc3d(K, neighbor_arc_img, opts.N_out, P, center3, R_cyl, axis_dir, vert_dir, opts.prefer_upper_half);
end

arcB3d_pts = [];
if opts.plot_arc_b && size(arc_b_img,1) > 0
    arcB3d_pts = reconstruct_arc3d(K, arc_b_img, opts.N_out, P, center3, R_cyl, axis_dir, vert_dir, opts.prefer_upper_half);
end

nodal3d = reconstruct_nodal3d(K, nodal_ij_img, P, center3, R_cyl, axis_dir, vert_dir, opts.prefer_upper_half);

%% 7) Fix the global scale using homework spacing d=1 (optional)
[arc3d_pts, arcB3d_pts, arcN3d_pts, nodal3d, center3, t, R_cyl, scale_hw, dist_A_neighbor] = ...
    apply_homework_spacing_scale( ...
        opts.use_hw_spacing, opts.d_hw, opts.arc_choice, opts.neighboring_arc_choice, ...
        arc3d_pts, arcB3d_pts, arcN3d_pts, nodal3d, center3, t, R_cyl);
if opts.print_scale
    fprintf('scale_hw: %f\n', scale_hw);
end

%% 8) Print points (camera frame)
if opts.print_arc_points
    print_points_camera(opts.arc_choice, arc3d_pts, opts.N_out);
end

%% 9) Print points (Axis+Vertical frame)
if opts.print_arc_points_axis_vertical
    print_points_axis_vertical(opts.arc_choice, arc3d_pts, opts.N_out, K, v_vertical, axis_dir);
end

%% 10) Summary + save
fprintf('\n=== Part 5/6 core (camera frame) ===\n');
fprintf('Arc A: %d/%d intersections\n', size(arc3d_pts,1), opts.N_out);
fprintf('R = %.6f\n', R_cyl);
if opts.plot_arc_b
    fprintf('Arc B: %d/%d intersections\n', size(arcB3d_pts,1), opts.N_out);
end
if opts.use_hw_spacing && isfinite(dist_A_neighbor)
    fprintf('[HW scale] dist(%s,%s)=%.6f, scale_hw=%.6f, d_hw=%.3f\n', ...
        opts.arc_choice, opts.neighboring_arc_choice, dist_A_neighbor, scale_hw, opts.d_hw);
end

save(fullfile(matDir, 'arc3d_points.mat'), ...
    'arc3d_pts','arcB3d_pts','arcN3d_pts','nodal3d', ...
    'axis_dir','center3','R_cyl', ...
    'K','H_E','H','R','t','n_plane','v_vertical', ...
    'opts','scale_hw','dist_A_neighbor', ...
    'C_img','C_plane','cx','cy');
fprintf('Saved: arc3d_points.mat\n');

%% ---- Local helper functions (kept in this file for simplicity) ----
function opts = default_opts()
    %DEFAULT_OPTS Default settings for Part 5/6 reconstruction.
    % You can change these values at the top of the script without touching the math.
    opts.arc_choice = 'a';             % 'a', 'a2'
    opts.N_out = 12;                   % # 3D points along the chosen arc
    opts.plot_arc_b = true;            % also reconstruct arc_b (used by plotting)
    opts.use_nodal_point_file = false; % if true, use nodal_point.mat instead of auto intersection
    opts.prefer_upper_half = true;     % pick ray-cylinder intersection on "upper" side (needs v_vertical)
    opts.print_arc_points = true;      % print reconstructed points (camera frame)
    opts.print_arc_points_axis_vertical = true; % also print in Axis+Vertical frame
    opts.print_circle = true;          % print circle center/radius used for reconstruction
    opts.print_scale = true;           % print the applied homework scale factor (if enabled)

    % --- Parameters for metric scale d=1 ---
    opts.use_hw_spacing = true;
    opts.d_hw = 1;
    opts.neighboring_arc_choice = 'a2';
end

function [K, H_E, H, v_axis, v_vertical] = load_calibration(matDir)
    %LOAD_CALIBRATION Load K, rectification, and vanishing points from matfiles.
    % Returns:
    %   K, H_E, H : calibration and plane homography (H is plane->image)
    %   v_axis, v_vertical : vanishing points in homogeneous image coords
    S = load(fullfile(matDir, 'calibration_K.mat'), 'K','H_E','H','v_axis','v_vertical');
    K = double(S.K);
    H_E = double(S.H_E);
    if isfield(S,'H'), H = double(S.H); else, H = inv(H_E); end
    v_axis = double(S.v_axis(:));
    if isfield(S,'v_vertical'), v_vertical = double(S.v_vertical(:)); else, v_vertical = []; end
end

function C_img = load_perp_conic(matDir)
    %LOAD_PERP_CONIC Load the fitted conic of the perpendicular arc from matfiles.
    % This is the ellipse in the original image that becomes a circle after rectification.
    if ~exist(fullfile(matDir, 'perp_conic.mat'),'file')
        error('Missing perp_conic.mat. Run hmw_3_2_extra_fit_arc_conic.m to generate it (it saves C_img).');
    end
    Scon = load(fullfile(matDir, 'perp_conic.mat'));
    if ~isfield(Scon,'C_img')
        error('perp_conic.mat exists but does not contain variable C_img. Re-run hmw_3_3_euclidean_rectification.m.');
    end
    C_img = normalize_conic(double(Scon.C_img));
    fprintf('\nLoaded: perp_conic.mat (C_img)\n');
end

function nodal_ij_img = load_nodal_point(matDir)
    %LOAD_NODAL_POINT Load the manually selected nodal point (pixel coords).
    Sn = load(fullfile(matDir, 'nodal_point.mat'));
    nodal_ij_img = double(Sn.nodal_point(1,1:2));
end

function [R, t, n_plane, r1, r2, r3] = plane_pose_from_homography(K, H)
    %PLANE_POSE_FROM_HOMOGRAPHY Recover plane pose (R,t) from homography (up to scale).
    % The homography is assumed to be plane->image, with known K.
    % Returns:
    %   R,t : rotation/translation of the plane coordinate system in camera frame
    %   r1,r2,r3 : plane axes in camera coords (columns of R)
    %   n_plane  : plane normal in camera coords (r3)
    A = K \ H;
    a1 = A(:,1); a2 = A(:,2); a3 = A(:,3);
    lam = 0.5 * (1/norm(a1) + 1/norm(a2));
    r1 = lam * a1;
    r2 = lam * a2;
    r3 = cross(r1, r2);

    R0 = [r1 r2 r3];
    [U,~,V] = svd(R0);
    R = U*V';
    if det(R) < 0
        U(:,3) = -U(:,3);
        R = U*V';
    end
    r1 = R(:,1); r2 = R(:,2); r3 = R(:,3);
    t = lam * a3;
    n_plane = r3;
end

function [C_plane, cx, cy, R_cyl] = conic_to_circle_on_plane(C_img, H_E)
    %CONIC_TO_CIRCLE_ON_PLANE Transfer the image conic to the rectified plane and
    % extract circle parameters (center and radius) in Euclidean plane coordinates.
    H_E_inv = inv(H_E);
    C_plane = H_E_inv' * C_img * H_E_inv;  % x_e = H_E x_img
    C_plane = normalize_conic(C_plane);
    [cx, cy, R_cyl] = circle_from_conic(C_plane);
end

function [axis_dir, vert_dir] = camera_directions(K, v_axis, v_vertical)
    %CAMERA_DIRECTIONS Convert vanishing points to unit 3D directions in camera frame.
    % axis_dir is always returned; vert_dir is empty if v_vertical is missing.
    axis_dir = K \ v_axis;
    axis_dir = axis_dir / norm(axis_dir);

    vert_dir = [];
    if numel(v_vertical) > 0
        vert_dir = (K \ v_vertical);
        vert_dir = vert_dir / norm(vert_dir);
    end
end

function arc3d_pts = reconstruct_arc3d(K, arc_img, N_out, P, center3, R_cyl, axis_dir, vert_dir, prefer_upper_half)
    %RECONSTRUCT_ARC3D Sample N_out image points along an arc and reconstruct 3D points.
    % The 3D points are obtained by intersecting each camera ray with the cylinder.
    if isempty(arc_img) || size(arc_img,1) < 2
        arc3d_pts = [];
        return;
    end
    [xS, yS] = sample_spline_by_arclen(arc_img, N_out);
    u = [xS(:) yS(:) ones(N_out,1)].';
    arc3d_pts = intersect_rays_with_cylinder(K, u, P, center3, R_cyl, axis_dir, vert_dir, prefer_upper_half);
end

function nodal3d = reconstruct_nodal3d(K, nodal_ij_img, P, center3, R_cyl, axis_dir, vert_dir, prefer_upper_half)
    %RECONSTRUCT_NODAL3D Reconstruct the 3D point corresponding to one nodal pixel.
    uN = [nodal_ij_img(:); 1];
    nodal3d_pts = intersect_rays_with_cylinder(K, uN, P, center3, R_cyl, axis_dir, vert_dir, prefer_upper_half);
    nodal3d = [];
    if size(nodal3d_pts,1) > 0
        nodal3d = nodal3d_pts(1,:).';
    end
end

function [arc3d_pts, arcB3d_pts, arcN3d_pts, nodal3d, center3, t, R_cyl, scale_hw, dist_A_neighbor] = ...
    apply_homework_spacing_scale(use_hw_spacing, d_hw, arc_choice, neighboring_arc_choice, ...
                                 arc3d_pts, arcB3d_pts, arcN3d_pts, nodal3d, center3, t, R_cyl)
    %APPLY_HOMEWORK_SPACING_SCALE Fix the unknown global scale using the given spacing d=1.
    % We estimate the distance between two reconstructed neighboring arcs (A and A2)
    % using nearest-neighbor distances, then rescale everything so that it equals d_hw.
    scale_hw = 1;
    dist_A_neighbor = NaN;
    if ~use_hw_spacing
        return;
    end
    if size(arcN3d_pts,1) < 3 || size(arc3d_pts,1) < 3
        fprintf('\n[HW scale] Neighbor arc not available or insufficient 3D points; skipping d=%.3f scaling.\n', d_hw);
        return;
    end

    % No planarity assumption: estimate spacing directly between the two reconstructed 3D curves.
    dist_A_neighbor = estimate_curve_spacing_nn(arc3d_pts, arcN3d_pts);
    if ~(isfinite(dist_A_neighbor) && dist_A_neighbor > 1e-9)
        fprintf('\n[HW scale] Curve spacing estimate unstable; skipping d=%.3f scaling.\n', d_hw);
        return;
    end

    scale_hw = d_hw / dist_A_neighbor;
    fprintf('\n[HW scale] Estimated spacing(%s,%s)=%.6f (current units). Applying scale factor s=%.6f so that d=%.3f.\n', ...
        arc_choice, neighboring_arc_choice, dist_A_neighbor, scale_hw, d_hw);

    % Apply isotropic scaling to metric quantities.
    arc3d_pts  = scale_hw * arc3d_pts;
    arcN3d_pts = scale_hw * arcN3d_pts;
    arcB3d_pts = scale_hw * arcB3d_pts;
    if numel(nodal3d) > 0, nodal3d = scale_hw * nodal3d; end
    center3 = scale_hw * center3;
    t       = scale_hw * t;
    R_cyl   = scale_hw * R_cyl;
end

function print_points_camera(arc_choice, arc3d_pts, N_out)
    %PRINT_POINTS_CAMERA Print reconstructed 3D points in the camera frame.
    fprintf('\n=== 3D points on arc_choice = ''%s'' (camera frame) ===\n', arc_choice);
    if isempty(arc3d_pts)
        fprintf('No 3D points reconstructed (arc3d_pts is empty).\n');
        return;
    end
    nPrint = min(N_out, size(arc3d_pts,1));
    for ii = 1:nPrint
        fprintf('%2d: [%.6f, %.6f, %.6f]\n', ii, arc3d_pts(ii,1), arc3d_pts(ii,2), arc3d_pts(ii,3));
    end
    if size(arc3d_pts,1) < N_out
        fprintf('(Only %d/%d points available due to missing ray-cylinder intersections.)\n', size(arc3d_pts,1), N_out);
    end
end

function print_points_axis_vertical(arc_choice, arc3d_pts, N_out, K, v_vertical, axis_dir)
    % Pure rotation for interpretability:
    %   X_axis = cylinder axis direction
    %   Z_up   = world vertical (from v_vertical), orthogonalized wrt X_axis
    %   Y      = Z_up x X_axis (right-handed)
    fprintf('\n=== 3D points on arc_choice = ''%s'' (Axis+Vertical frame: X=axis, Z=vertical) ===\n', arc_choice);
    if isempty(arc3d_pts)
        fprintf('No 3D points reconstructed (arc3d_pts is empty).\n');
        return;
    end
    if numel(v_vertical) == 0
        fprintf('v_vertical not available; cannot build Axis+Vertical frame.\n');
        return;
    end

    axis_s = axis_dir(:) / norm(axis_dir);
    vert_s = (K \ v_vertical(:));
    vert_s = vert_s / norm(vert_s);
    vert_s = vert_s - (axis_s.' * vert_s) * axis_s; % orthogonalize to axis
    if norm(vert_s) < 1e-9
        fprintf('Axis+Vertical frame unstable (vertical ~ collinear with axis).\n');
        return;
    end

    z_s = vert_s / norm(vert_s);
    y_s = cross(z_s, axis_s);
    if norm(y_s) < 1e-9
        fprintf('Axis+Vertical frame unstable (cross product ~0).\n');
        return;
    end

    y_s = y_s / norm(y_s);
    R_cs = [axis_s, y_s, z_s]; % columns are AV axes in camera coords
    arc3d_av = (R_cs.' * arc3d_pts.').';

    nPrint = min(N_out, size(arc3d_av,1));
    for ii = 1:nPrint
        fprintf('%2d: [%.6f, %.6f, %.6f]\n', ii, arc3d_av(ii,1), arc3d_av(ii,2), arc3d_av(ii,3));
    end
    if size(arc3d_av,1) < N_out
        fprintf('(Only %d/%d points available due to missing ray-cylinder intersections.)\n', size(arc3d_av,1), N_out);
    end
end

function [X3, ok] = intersect_rays_with_cylinder(K, u, P, axis_point3, R, axis_dir, vert_dir, prefer_upper)
    %INTERSECT_RAYS_WITH_CYLINDER Intersect camera rays with the cylinder surface.
    % Input u is 3xN homogeneous image points. Output X3 is Nx3 3D points.
    if isvector(u), u = u(:); end
    N = size(u,2);
    Xall = nan(N,3);
    ok = false(N,1);
    C = axis_point3(:);

    for i = 1:N
        d = K \ u(:,i);
        d = d / norm(d);

        Ad = d.' * P * d;
        Bd = -2 * (C.' * P * d);
        Cd = (C.' * P * C) - R^2;
        disc = Bd^2 - 4*Ad*Cd;
        if ~(isfinite(disc) && disc >= 0 && abs(Ad) > 1e-12), continue; end

        s1 = (-Bd - sqrt(disc)) / (2*Ad);
        s2 = (-Bd + sqrt(disc)) / (2*Ad);
        s = choose_cylinder_intersection_s(s1, s2, d, C, axis_dir, vert_dir, prefer_upper);
        if isempty(s) || ~isfinite(s), continue; end

        Xall(i,:) = (s * d).';
        ok(i) = true;
    end
    X3 = Xall(ok,:);
end

function pts = load_diagonal_arc_points(choice)
    %LOAD_DIAGONAL_ARC_POINTS Load one of the saved diagonal arcs from matfiles.
    % choice: 'a', 'a2', or 'b'
    baseDir = fileparts(mfilename('fullpath'));
    matDir = fullfile(baseDir, 'matfiles');
    switch lower(strtrim(choice))
        case 'a'
            f = fullfile(matDir, 'arc_a.mat');
        case 'a2'
            f = fullfile(matDir, 'arc_a2.mat');
        case 'b'
            f = fullfile(matDir, 'arc_b.mat');
        otherwise
            error('Unknown arc_choice: %s (use ''a'',''a2'',''b'')', choice);
    end
    pts = load_arc_points_auto(f);
end

function pts = try_load_diagonal_arc_points(choice)
    %TRY_LOAD_DIAGONAL_ARC_POINTS Same as load_diagonal_arc_points, but returns [] on failure.
    try
        pts = load_diagonal_arc_points(choice);
    catch
        pts = [];
    end
end

function Cn = normalize_conic(C)
    % Symmetrize and normalize a conic matrix (scale is arbitrary).
    C = (C + C')/2;
    if abs(C(3,3)) > 1e-12
        Cn = C / C(3,3);
    else
        Cn = C / max(norm(C(:)), 1e-12);
    end
end

function [cx, cy, r] = circle_from_conic(C)
    % Extract circle parameters from a (nearly) circle conic in inhomogeneous coords.
    % Conic equation: [x y 1] * C * [x y 1]' = 0.
    C = (C + C')/2;
    A = C(1:2,1:2);
    B = C(1:2,3);
    f = C(3,3);

    % Ensure "circle-like" sign convention (alpha > 0)
    alpha = trace(A)/2;
    if alpha < 0
        A = -A; B = -B; f = -f;
        alpha = trace(A)/2;
    end
    if ~(isfinite(alpha) && abs(alpha) > 1e-12)
        error('Degenerate conic (alpha ~ 0).');
    end

    % Center from gradient: 2 A x + 2 B = 0  => x = -A^{-1} B
    c = -(A \ B);
    cx = c(1); cy = c(2);

    % For a circle: A = alpha I, B = -alpha c, f = alpha(c^T c - r^2)
    r2 = (c.' * c) - f/alpha;
    if ~(isfinite(r2) && r2 > 0)
        error('Invalid radius^2 extracted from conic: %.3e', r2);
    end
    r = sqrt(r2);
end

function d = estimate_curve_spacing_nn(X, Y)
    % Robust spacing between two 3D point sets representing two neighboring arcs.
    % We compute the median of nearest-neighbor distances in both directions and average.
    X = double(X); Y = double(Y);
    X = X(all(isfinite(X),2),:);
    Y = Y(all(isfinite(Y),2),:);
    if size(X,1) < 2 || size(Y,1) < 2
        d = NaN;
        return;
    end
    dx = nan(size(X,1),1);
    for i = 1:size(X,1)
        dif = Y - X(i,:);
        dx(i) = sqrt(min(sum(dif.^2, 2)));
    end
    dy = nan(size(Y,1),1);
    for j = 1:size(Y,1)
        dif = X - Y(j,:);
        dy(j) = sqrt(min(sum(dif.^2, 2)));
    end
    dx = dx(isfinite(dx));
    dy = dy(isfinite(dy));
    if isempty(dx) || isempty(dy)
        d = NaN;
    else
        d = 0.5*(median(dx) + median(dy));
    end
end

function s = choose_cylinder_intersection_s(s1, s2, ray_dir, axis_point3, axis_dir, vert_dir, prefer_upper)
    %CHOOSE_CYLINDER_INTERSECTION_S Choose the correct ray-cylinder intersection.
    % The quadratic gives two solutions (near/far). If vertical direction is known,
    % we pick the one on the "upper" side of the vault.
    s = [];
    cand = [s1 s2];
    cand = cand(isfinite(cand) & cand > 1e-6);
    if isempty(cand), return; end
    if numel(cand) == 1 || numel(vert_dir) == 0
        s = min(cand);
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
        r = X - Xax;
        scores(k) = v.' * r;
    end
    if prefer_upper, [~, idx] = max(scores); else, [~, idx] = min(scores); end
    s = cand(idx);
end

function [p, ok] = polyline_intersection_point(A, B)
    %POLYLINE_INTERSECTION_POINT Find the first intersection point of two polylines.
    % Used to auto-detect a nodal point as the intersection A ∩ B.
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
    %SEG_INTERSECT_2D Intersection of two 2D segments (returns hit + intersection point).
    hit = false;
    x = [NaN NaN];
    p1 = p1(:); p2 = p2(:); q1 = q1(:); q2 = q2(:);
    r = p2 - p1;
    s = q2 - q1;
    rxs = r(1)*s(2) - r(2)*s(1);
    qp = q1 - p1;
    if abs(rxs) < 1e-12, return; end
    t = (qp(1)*s(2) - qp(2)*s(1)) / rxs;
    u = (qp(1)*r(2) - qp(2)*r(1)) / rxs;
    if t >= 0 && t <= 1 && u >= 0 && u <= 1
        xi = p1 + t*r;
        x = [xi(1) xi(2)];
        hit = true;
    end
end


