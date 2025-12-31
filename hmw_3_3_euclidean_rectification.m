%% ============================================================
%  PART 3 — Euclidean rectification (metric upgrade) + ROI plot
%
%  Goal (homework point 3):
%    Show the Euclidean-rectified view "around" the relevant area and verify
%    that the fitted ellipse becomes a circle after the metric upgrade.
%
%  Uses what you already have from:
%    - part1_2hmw.m               : provides clicked_points(.mat) + H_A logic
%    - compute_perp_arc_from_ab.m : produces arc_perp.mat (arc_pts)
%    - fit_arc_conic.m            : fits conic C (optional; we can refit if missing)
%
%  This script is runnable end-to-end as long as these files exist:
%    - San Maurizio.jpg
%    - clicked_points.mat
%    - clicked_points2.mat
%    - arc_perp.mat   (recommended) OR arc_points2.mat
%
%  Outputs in workspace:
%    - H_A : affine rectification homography
%    - H_E : Euclidean rectification homography (final)
%    - C_img, C_aff, C_plane : conics at each stage
%% ============================================================

%close all; clear; clc;

%% 0) Auto-load inputs
assert(exist('San Maurizio.jpg','file')==2, 'Missing image file: San Maurizio.jpg');
I = imread('San Maurizio.jpg');

% Arc points (prefer arc_perp.mat produced from arc_a/arc_b via compute_perp_arc_from_ab.m)
arc_pts = [];
if exist('arc_perp.mat','file')==2
    S = load('arc_perp.mat');
    if isfield(S,'arc_pts'), arc_pts = S.arc_pts; end
    if isempty(arc_pts) && isfield(S,'arc_perp_pts'), arc_pts = S.arc_perp_pts; end
elseif exist('arc_points2.mat','file')==2
    S = load('arc_points2.mat');
    if isfield(S,'arc_pts'), arc_pts = S.arc_pts; end
end
assert(~isempty(arc_pts) && size(arc_pts,2)==2 && size(arc_pts,1)>=6, ...
    'Missing/invalid arc points. Ensure arc_perp.mat (or arc_points2.mat) exists with Nx2 arc_pts.');

% Compute H_A from clicked points (same logic as part1_2hmw.m)
assert(exist('clicked_points.mat','file')==2,  'Missing clicked_points.mat');
assert(exist('clicked_points2.mat','file')==2, 'Missing clicked_points2.mat');
[H_A, p, q, l_inf] = compute_HA_from_clicked('clicked_points.mat', 'clicked_points2.mat'); %#ok<NASGU>

%% 1) Fit conic in IMAGE coords (or reuse if you already computed C elsewhere)
% We refit deterministically from arc_pts to make this script standalone.
C = fit_conic_DLT(arc_pts(:,1), arc_pts(:,2));
C_img = (C + C')/2;
C_img = normalize_conic(C_img);

%% (Optional) BEFORE plot: original ROI + fitted ellipse
plot_before = true;
if plot_before
    arc_x = arc_pts(:,1); arc_y = arc_pts(:,2);
    pad = 250; % increase this to zoom out on the ORIGINAL image ROI
    xmin = max(1, floor(min(arc_x) - pad));
    xmax = min(size(I,2), ceil(max(arc_x) + pad));
    ymin = max(1, floor(min(arc_y) - pad));
    ymax = min(size(I,1), ceil(max(arc_y) + pad));

    figure; imshow(I); hold on; axis on;
    xlim([xmin xmax]); ylim([ymin ymax]);
    title('Before: original (ROI) + fitted conic (ellipse)');
    plot(arc_x, arc_y, 'y.', 'MarkerSize', 12);

    ca = C_img(1,1);
    cb = 2*C_img(1,2);
    cc = C_img(2,2);
    cd = 2*C_img(1,3);
    ce = 2*C_img(2,3);
    cf = C_img(3,3);

    [Xg, Yg] = meshgrid(linspace(xmin, xmax, 700), linspace(ymin, ymax, 700));
    F = ca*Xg.^2 + cb*Xg.*Yg + cc*Yg.^2 + cd*Xg + ce*Yg + cf;
    contour(Xg, Yg, F, [0 0], 'r-', 'LineWidth', 2);
    lgd = legend({'arc pts','fitted conic'}, 'Location','best');
    set(lgd, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k');
    hold off;
end

%% 2) Move conic to AFFINE-RECTIFIED plane
H_A_inv = inv(H_A);
C_aff = H_A_inv' * C_img * H_A_inv;
C_aff = (C_aff + C_aff')/2;
C_aff = normalize_conic(C_aff);

%% 3) Metric upgrade (Euclidean rectification)
% In the affine-rectified plane, the image of the absolute conic becomes a
% symmetric 2x2 matrix up to scale. Here we use the quadratic part of the
% fitted ellipse as a metric constraint (ellipse -> circle).
Q = (C_aff(1:2,1:2) + C_aff(1:2,1:2)')/2;
if trace(Q) < 0, Q = -Q; end

% IMPORTANT:
% If point transform is x_e = M * x_aff, then conic transforms as
%   C_e = H_M^{-T} * C_aff * H_M^{-1}, with H_M = [M 0; 0 1].
% To make the ellipse quadratic part become isotropic (≈I), we need
%   Q = M^T * M   (so that M^{-T} Q M^{-1} = I).
% Therefore we should use a matrix square-root of Q, e.g. Cholesky.
M = chol(Q, 'upper');     % Q = M^T M

H_M = [M(1,1) M(1,2) 0;
       M(2,1) M(2,2) 0;
       0      0      1];

H_E = H_M * H_A;          % final Euclidean rectification (image -> Euclidean plane)

%% 4) Diagnostics: ellipse -> circle checks
H_M_inv = inv(H_M);
C_euc_from_aff = H_M_inv' * C_aff * H_M_inv;
C_euc_from_aff = (C_euc_from_aff + C_euc_from_aff')/2;
C_euc_from_aff = normalize_conic(C_euc_from_aff);

Qa = C_euc_from_aff(1,1);
Qb = 2*C_euc_from_aff(1,2);
Qc = C_euc_from_aff(2,2);
fprintf('\n=== Euclidean rectification diagnostics (ellipse -> circle) ===\n');
fprintf('  b (xy term) = %.3e (should be ~0)\n', Qb);
fprintf('  a-c         = %.3e (should be ~0)\n', Qa - Qc);
fprintf('  cond(Q)     = %.3e (very large => unstable)\n', cond(Q));

%% 5) AFTER plot (the one you want for Point 3): ROI-aligned Euclidean image + circle overlay
% This produces a stable "around" view centered on the rectified circle.

% Rectify arc points (Euclidean plane coords)
arc_h = [arc_pts(:,1) arc_pts(:,2) ones(size(arc_pts,1),1)]';
arc_e = H_E * arc_h;
arc_e = arc_e ./ arc_e(3,:);
xe = arc_e(1,:); ye = arc_e(2,:);

% Transform conic into Euclidean-plane coords: x_e = H_E x_img
H_E_inv = inv(H_E);
C_plane = H_E_inv' * C_img * H_E_inv;
C_plane = (C_plane + C_plane')/2;
C_plane = normalize_conic(C_plane);

% Fit a circle directly to rectified arc points for visualization (robust)
[cx_fit, cy_fit, r_fit] = fit_circle_ls(xe.', ye.');
th = linspace(0, 2*pi, 720);
circ_e = [cx_fit + r_fit*cos(th);
          cy_fit + r_fit*sin(th);
          ones(1, numel(th))];

% Display-only similarity for nice scaling (does not change geometry)
use_display_similarity = true;
r_target_px = 900;
if use_display_similarity
    s_vis = r_target_px / max(r_fit, 1e-9);
    T = [1 0 -cx_fit;
         0 1 -cy_fit;
         0 0  1];
    S = [s_vis 0 0;
         0 s_vis 0;
         0 0 1];
    H_disp = S * T;
    H_E_vis = H_disp * H_E;
    tformE = projective2d(H_E_vis');
else
    H_disp = eye(3); %#ok<UNRCH>
    tformE = projective2d(H_E'); %#ok<UNRCH>
end

arc_e_vis = H_disp * [xe; ye; ones(size(xe))];
arc_e_vis = arc_e_vis ./ arc_e_vis(3,:);

% Re-fit circle in DISPLAY coordinates (this is what we actually show on screen)
[cxv, cyv, rv] = fit_circle_ls(arc_e_vis(1,:).', arc_e_vis(2,:).');
th = linspace(0, 2*pi, 720);
circ_vis = [cxv + rv*cos(th);
            cyv + rv*sin(th);
            ones(1, numel(th))];

% --- ROI selection (centered on the *display* circle) ---
% IMPORTANT: after H_disp, the circle center is (cxv, cyv) (often near 0,0),
% not (cx_fit*s_vis, cy_fit*s_vis). Center the ROI using display coords.
circle_margin = 1.5;     % ROI half-size = circle_margin * rv  (increase to zoom out)
Wpx = 1800;               % output width (pixels)
Hpx = 1800;               % keep square so circles look like circles

half = max(1, circle_margin * rv);
xmin = cxv - half; xmax = cxv + half;
ymin = cyv - half; ymax = cyv + half;

R_roi = imref2d([Hpx Wpx], [xmin xmax], [ymin ymax]);
I_euc_roi = imwarp(I, tformE, 'OutputView', R_roi, 'FillValues', 0);

figure;
imshow(I_euc_roi, R_roi); hold on; axis on; axis equal;
title('After: Euclidean rectification (ROI) + rectified arc points (yellow) + circle (red)');
plot(arc_e_vis(1,:), arc_e_vis(2,:), 'y.', 'MarkerSize', 10);
plot(circ_vis(1,:),  circ_vis(2,:),  'r-', 'LineWidth', 2);
legend({'rectified arc pts','circle fit'}, 'Location','best');

% Numeric check (in display coords)
resid2 = hypot(arc_e_vis(1,:)-cxv, arc_e_vis(2,:)-cyv) - rv;
fprintf('\n=== ROI circle residuals (display coords) ===\n');
fprintf('  RMS=%.3f px, max=%.3f px\n', sqrt(mean(resid2.^2)), max(abs(resid2)));

% Circularity ratio (report-friendly scalar):
% r_i = distance(point_i, fitted_center). Perfect circle => all r_i equal => ratio = 1.
r_i = hypot(arc_e_vis(1,:)-cxv, arc_e_vis(2,:)-cyv);
r_i = r_i(isfinite(r_i) & r_i > 1e-9);
if ~isempty(r_i)
    circ_ratio = max(r_i) / min(r_i);
    fprintf('  circularity ratio max(r_i)/min(r_i) = %.6f (ideal = 1)\n', circ_ratio);
end
hold off;

%% 6) (Optional) Plot rectified conic in Euclidean plane (implicit curve)
plot_conic_in_plane = true;
if plot_conic_in_plane
    ca = C_plane(1,1);
    cb = 2*C_plane(1,2);
    cc = C_plane(2,2);
    cd = 2*C_plane(1,3);
    ce = 2*C_plane(2,3);
    cf = C_plane(3,3);

    figure; hold on; axis equal; grid on;
    title('Rectified conic in Euclidean plane (should look like a circle)');
    plot(xe, ye, 'y.', 'MarkerSize', 10);

    pad = 0.25;
    xmin2 = min(xe); xmax2 = max(xe);
    ymin2 = min(ye); ymax2 = max(ye);
    xr = xmax2 - xmin2; yr = ymax2 - ymin2;
    if xr < 1e-9, xr = 1; end
    if yr < 1e-9, yr = 1; end
    xmin2 = xmin2 - pad*xr; xmax2 = xmax2 + pad*xr;
    ymin2 = ymin2 - pad*yr; ymax2 = ymax2 + pad*yr;

    [Xg, Yg] = meshgrid(linspace(xmin2, xmax2, 900), linspace(ymin2, ymax2, 900));
    F = ca*Xg.^2 + cb*Xg.*Yg + cc*Yg.^2 + cd*Xg + ce*Yg + cf;
    contour(Xg, Yg, F, [0 0], 'r-', 'LineWidth', 2);
    legend({'rectified arc pts','rectified conic'}, 'Location','best');
    hold off;
end

%% --- Local functions ---
function Cn = normalize_conic(C)
    C = (C + C')/2;
    if abs(C(3,3)) > 1e-12
        Cn = C / C(3,3);
    else
        Cn = C / norm(C(:));
    end
end

function [cx, cy, r] = fit_circle_ls(x, y)
    % Algebraic LS circle fit:
    % x^2 + y^2 + A x + B y + C = 0
    % center = (-A/2, -B/2), r^2 = center^2 - C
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

function [H_A, p, q, l_inf] = compute_HA_from_clicked(file_pts, file_pts2)
    S1 = load(file_pts);
    S2 = load(file_pts2);
    assert(isfield(S1,'pts') && isfield(S2,'pts2'), ...
        'Expected variables pts and pts2 in clicked_points(.mat) files.');
    pts  = S1.pts;
    pts2 = S2.pts2;
    assert(size(pts,1) >= 6 && size(pts,2) >= 2,  'clicked_points.mat: pts must have at least 6 [x y] rows.');
    assert(size(pts2,1) >= 4 && size(pts2,2) >= 2, 'clicked_points2.mat: pts2 must have at least 4 [x y] rows.');

    c = [pts(3,1); pts(3,2); 1];
    d = [pts(4,1); pts(4,2); 1];
    e = [pts(5,1); pts(5,2); 1];
    f = [pts(6,1); pts(6,2); 1];

    p = [pts2(1,1); pts2(1,2); 1];
    q = [pts2(2,1); pts2(2,2); 1];
    r = [pts2(3,1); pts2(3,2); 1];
    s = [pts2(4,1); pts2(4,2); 1];

    vlcd = cross(c, d);
    vlef = cross(e, f);
    v_vertical = cross(vlcd, vlef);
    v_vertical = v_vertical / v_vertical(3);

    hlqp = cross(q, p);
    hlrs = cross(r, s);
    v_perp = cross(hlqp, hlrs);
    v_perp = v_perp / v_perp(3);

    l_inf = cross(v_vertical, v_perp);
    l_inf = l_inf / l_inf(3);

    H_A = [1 0 0;
           0 1 0;
           l_inf(1) l_inf(2) l_inf(3)];
end

function C = fit_conic_DLT(x, y)
    % Conic fit by DLT + Hartley normalization.
    x = x(:); y = y(:);
    [xn, yn, T] = normalize_2d_points(x, y);
    D = [xn.^2, xn.*yn, yn.^2, xn, yn, ones(size(xn))];
    [~,~,V] = svd(D, 0);
    p = V(:,end);
    a=p(1); b=p(2); c=p(3); d=p(4); e=p(5); f=p(6);
    Cn = [a, b/2, d/2;
          b/2, c, e/2;
          d/2, e/2, f];
    C = T' * Cn * T;
end

function [xn, yn, T] = normalize_2d_points(x, y)
    mx = mean(x); my = mean(y);
    x0 = x - mx; y0 = y - my;
    mean_dist = mean(sqrt(x0.^2 + y0.^2));
    if mean_dist < 1e-12
        s = 1;
    else
        s = sqrt(2) / mean_dist;
    end
    T = [s 0 -s*mx;
         0 s -s*my;
         0 0  1];
    pts = (T * [x y ones(size(x))]')';
    xn = pts(:,1);
    yn = pts(:,2);
end


