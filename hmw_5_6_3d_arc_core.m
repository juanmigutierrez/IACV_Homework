%% PART 5/6 — Core (no plots)
% Runs the 3D reconstruction and saves arc3d_points.mat for plotting.

close all; clear; clc;

%% Options
arc_choice = 'a';           % 'a', 'a2', or 'b'
N_out = 12;                 % number of 3D points on the chosen diagonal arc
plot_arc_b = true;          % also reconstruct arc_b
use_nodal_point_file = false; % if true, use nodal_point.mat instead of auto intersection
prefer_upper_half = true;   % pick the ray-cylinder intersection on the "upper" side (needs v_vertical)

%% Load inputs
S = load('calibration_K.mat', 'K','H_E','H','v_axis','v_vertical');
K = double(S.K); H_E = double(S.H_E);
if isfield(S,'H'), H = double(S.H); else, H = inv(H_E); end
v_axis = double(S.v_axis(:));
if isfield(S,'v_vertical'), v_vertical = double(S.v_vertical(:)); else, v_vertical = []; end

Sarc = load('arc_perp.mat');
arc_perp_img = double(Sarc.arc_pts);

diag_arc_img = load_diagonal_arc_points(arc_choice);
arc_b_img = load_diagonal_arc_points('b');

Sn = load('nodal_point.mat');
nodal_ij_img = double(Sn.nodal_point(1,1:2));
[nodal_ij_img_auto, okN] = polyline_intersection_point(diag_arc_img, arc_b_img);
if okN && ~use_nodal_point_file, nodal_ij_img = nodal_ij_img_auto; end

%% 1) Plane pose from homography (up to scale)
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

%% 2) Fit circle on rectified cross-section (cylinder radius + axis point)
perp_h = [arc_perp_img(:,1) arc_perp_img(:,2) ones(size(arc_perp_img,1),1)]';
perp_e = H_E * perp_h;
perp_e = perp_e ./ perp_e(3,:);
Xe = perp_e(1,:).'; Ye = perp_e(2,:).';
[cx, cy, R_cyl] = fit_circle_ls(Xe, Ye);
center3 = r1*cx + r2*cy + t;

if center3(3) < 0
    r1 = -r1; r2 = -r2; r3 = -r3; t = -t;
    R = -R;
    n_plane = r3;
    center3 = -center3;
end

%% 3) Cylinder axis direction (camera frame)
axis_dir = K \ v_axis;
axis_dir = axis_dir / norm(axis_dir);

vert_dir = [];
if numel(v_vertical) > 0
    vert_dir = (K \ v_vertical);
    vert_dir = vert_dir / norm(vert_dir);
end

%% 4) Ray–cylinder intersections
[xS, yS] = sample_spline_by_arclen(diag_arc_img, N_out);
u = [xS(:) yS(:) ones(N_out,1)].';

P = eye(3) - axis_dir*axis_dir.'; % projector onto plane ⟂ axis
[arc3d_pts, ok] = intersect_rays_with_cylinder(K, u, P, center3, R_cyl, axis_dir, vert_dir, prefer_upper_half);

arcB3d_pts = [];
okB = false(0,1);
if plot_arc_b && size(arc_b_img,1) > 0
    [xB, yB] = sample_spline_by_arclen(arc_b_img, N_out);
    uB = [xB(:) yB(:) ones(N_out,1)].';
    [arcB3d_pts, okB] = intersect_rays_with_cylinder(K, uB, P, center3, R_cyl, axis_dir, vert_dir, prefer_upper_half);
end

uN = [nodal_ij_img(:); 1];
nodal3d_pts = intersect_rays_with_cylinder(K, uN, P, center3, R_cyl, axis_dir, vert_dir, prefer_upper_half);
nodal3d = [];
if size(nodal3d_pts,1) > 0, nodal3d = nodal3d_pts(1,:).'; end

fprintf('\n=== Part 5/6 core (camera frame) ===\n');
fprintf('Arc A: %d/%d intersections\n', size(arc3d_pts,1), N_out);
fprintf('R = %.6f\n', R_cyl);
if plot_arc_b, fprintf('Arc B: %d/%d intersections\n', size(arcB3d_pts,1), N_out); end

save('arc3d_points.mat', ...
    'arc3d_pts','arcB3d_pts','nodal3d', ...
    'axis_dir','center3','R_cyl', ...
    'K','H_E','H','R','t','n_plane','v_vertical', ...
    'arc_choice','N_out','plot_arc_b','use_nodal_point_file','prefer_upper_half');
fprintf('Saved: arc3d_points.mat\n');

%% ---- Local helpers ----
function [X3, ok] = intersect_rays_with_cylinder(K, u, P, axis_point3, R, axis_dir, vert_dir, prefer_upper)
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
    switch lower(strtrim(choice))
        case 'a'
            f = 'arc_a.mat';
        case 'a2'
            f = 'arc_a2.mat';
        case 'b'
            f = 'arc_b.mat';
        otherwise
            error('Unknown arc_choice: %s (use ''a'',''a2'',''b'')', choice);
    end
    pts = load_arc_points_auto(f);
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
        if c >= 2 && r >= 6
            cand = v(:,1:2);
        elseif r >= 2 && c >= 6
            cand = v(1:2,:).';
        else
            continue;
        end
        cand = double(cand);
        cand = cand(all(isfinite(cand),2),:);
        if size(cand,1) < 6, continue; end
        if size(cand,1) > bestScore
            bestScore = size(cand,1);
            best = cand;
        end
    end
    if isempty(best), error('No usable Nx2 point set inside %s', matfile); end
    pts = best;
end

function [xs, ys] = sample_spline_by_arclen(pts, N)
    x = pts(:,1); y = pts(:,2);
    ds = hypot(diff(x), diff(y));
    s = [0; cumsum(ds)];
    t = s / s(end);
    tq = linspace(0,1,N);
    xs = interp1(t, x, tq, 'pchip');
    ys = interp1(t, y, tq, 'pchip');
end

function [cx, cy, r] = fit_circle_ls(x, y)
    x = x(:); y = y(:);
    M = [x, y, ones(size(x))];
    b = -(x.^2 + y.^2);
    p = M \ b;
    A = p(1); B = p(2); C = p(3);
    cx = -A/2; cy = -B/2;
    r = sqrt(max(cx^2 + cy^2 - C, 0));
end

function s = choose_cylinder_intersection_s(s1, s2, ray_dir, axis_point3, axis_dir, vert_dir, prefer_upper)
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


