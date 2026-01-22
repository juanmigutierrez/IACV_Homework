%% PART 3.3 — Euclidean rectification of plane π' (ellipse -> circle) + ROI plot
% Goal:
%   Build the Euclidean rectification homography H_E for the chosen vertical plane π'
%   (perpendicular to the cylinder axis). After rectification, the perpendicular arc
%   (cross-section) should look like a circle.
%
% Inputs (from matfiles/ and image):
%   - San Maurizio.jpg
%   - matfiles/affine_rectification.mat      (H_A)
%   - matfiles/arc_perp.mat                  (arc_pts)
%   - matfiles/perp_conic.mat                (C_img)
%   - matfiles/non_nodal_point.mat           (non_nodal_point)
%
% Outputs (to matfiles/):
%   - euclidean_rectification.mat (H_E, H_M, H_A)
%
% What this script does (simple):
%   1) Move the fitted conic to the affine-rectified plane (C_aff)
%   2) Use the ellipse quadratic part to compute a metric upgrade H_M (Cholesky)
%   3) Compose: H_E = H_M * H_A
%   4) Plot a nice ROI view and map the chosen non-apical point

%close all; clear; clc;

baseDir = fileparts(mfilename('fullpath'));
matDir = fullfile(baseDir, 'matfiles');
if exist(matDir, 'dir') ~= 7, mkdir(matDir); end

%% 1) Load inputs
I = imread('San Maurizio.jpg');

% Arc points
S = load(fullfile(matDir, 'arc_perp.mat'),'arc_pts');
arc_pts = S.arc_pts;

% Non-apical (non-nodal) point picked in the original image (required)
Snn = load(fullfile(matDir, 'non_nodal_point.mat'));
non_nodal_pt_img = double(Snn.non_nodal_point(1,1:2));

% Affine rectification (computed in Part 1 and saved)
Saff = load(fullfile(matDir, 'affine_rectification.mat'), 'H_A');
H_A = Saff.H_A;

% Conic in image coords (fit in Part 3.2 and saved)
Scon = load(fullfile(matDir, 'perp_conic.mat'), 'C_img');
C_img = normalize_conic(double(Scon.C_img));

%% 2) Move the conic to the AFFINE-RECTIFIED plane
% If points transform as x_aff = H_A * x_img, then conics transform as:
%   C_aff = H_A^{-T} * C_img * H_A^{-1}
H_A_inv = inv(H_A);
C_aff = H_A_inv' * C_img * H_A_inv;
C_aff = (C_aff + C_aff')/2;
C_aff = normalize_conic(C_aff);

%% 3) Metric upgrade (Euclidean rectification)
% In the affine plane, the cross-section is still an ellipse.
% We use its quadratic part as a metric constraint to "remove the stretch":
% ellipse -> circle.
Q = (C_aff(1:2,1:2) + C_aff(1:2,1:2)')/2;
if trace(Q) < 0, Q = -Q; end

% Cholesky factorization to obtain the metric upgrade:
% We want Q = M^T M  =>  M^{-T} Q M^{-1} = I
M = chol(Q, 'upper');     % Q = M^T M

H_M = [M(1,1) M(1,2) 0;
       M(2,1) M(2,2) 0;
       0      0      1];

% Final Euclidean rectification (image -> Euclidean plane)
H_E = H_M * H_A;

fprintf('\n=== Metric Rectification homography H_M ===\n');
fprintf('  H_M = \n');
fprintf('  %f %f %f\n', H_M(1,1), H_M(1,2), H_M(1,3));
fprintf('  %f %f %f\n', H_M(2,1), H_M(2,2), H_M(2,3));
fprintf('  %f %f %f\n', H_M(3,1), H_M(3,2), H_M(3,3));


fprintf('\n=== Euclidean rectification homography H_E ===\n');
fprintf('  H_E = \n');
fprintf('  %f %f %f\n', H_E(1,1), H_E(1,2), H_E(1,3));
fprintf('  %f %f %f\n', H_E(2,1), H_E(2,2), H_E(2,3));
fprintf('  %f %f %f\n', H_E(3,1), H_E(3,2), H_E(3,3));

%% 4) Diagnostics: ellipse -> circle checks (algebraic)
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

%% 5) ROI plot after Euclidean rectification (nice visualization)
% This makes a readable view centered around the rectified circle.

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

% Fit a circle to rectified arc points (for plotting and residuals)
[cx_fit, cy_fit, r_fit] = fit_circle_ls(xe.', ye.');
th = linspace(0, 2*pi, 720);
circ_e = [cx_fit + r_fit*cos(th);
          cy_fit + r_fit*sin(th);
          ones(1, numel(th))];

% Display-only similarity transform (does not change geometry)
% We just scale/translate so the circle is nicely visible in the figure.
r_target_px = 900;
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

arc_e_vis = H_disp * [xe; ye; ones(size(xe))];
arc_e_vis = arc_e_vis ./ arc_e_vis(3,:);

% Map non-nodal point (image -> Euclidean plane coords -> display coords)
pt_h = [non_nodal_pt_img(1); non_nodal_pt_img(2); 1];
pt_e = H_E * pt_h; pt_e = pt_e ./ pt_e(3);
pt_e_vis = H_disp * pt_e; pt_e_vis = pt_e_vis ./ pt_e_vis(3);
non_nodal_e = pt_e;
non_nodal_e_vis = pt_e_vis;
fprintf('\n=== Non-apical (non_nodal) point (image -> Euclidean plane) ===\n');
fprintf('  image (x,y)      = (%.3f, %.3f)\n', non_nodal_pt_img(1), non_nodal_pt_img(2));
fprintf('  plane (x_e,y_e)  = (%.6f, %.6f)\n', pt_e(1), pt_e(2));

% Re-fit circle in DISPLAY coordinates (this is what we actually show on screen)
[cxv, cyv, rv] = fit_circle_ls(arc_e_vis(1,:).', arc_e_vis(2,:).');
th = linspace(0, 2*pi, 720);
circ_vis = [cxv + rv*cos(th);
            cyv + rv*sin(th);
            ones(1, numel(th))];

% ROI selection (centered on the *display* circle)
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
title('After: Euclidean rectification (ROI)');
plot(arc_e_vis(1,:), arc_e_vis(2,:), 'y.', 'MarkerSize', 10);
plot(circ_vis(1,:),  circ_vis(2,:),  'r-', 'LineWidth', 2);
plot(non_nodal_e_vis(1), non_nodal_e_vis(2), 'mo', 'MarkerSize', 10, 'LineWidth', 2);
legend({'rectified arc pts','circle fit','non-nodal point'}, 'Location','best');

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

%% 6) Save (so later steps can run standalone)
save(fullfile(matDir, 'euclidean_rectification.mat'), 'H_E', 'H_M', 'H_A');
fprintf('Saved: euclidean_rectification.mat (H_E, H_M, H_A)\n');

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