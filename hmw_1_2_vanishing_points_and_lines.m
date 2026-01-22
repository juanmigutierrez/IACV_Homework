%% PART 1/2 — Vanishing points + vanishing line + affine rectification (H_A)
% Goal:
%   1) Compute the vanishing line l'_inf of a vertical plane perpendicular to the cylinder axis
%      using two vanishing points: vertical direction + across-nave (⊥ axis) direction.
%   2) Compute the vanishing point of the cylinder axis direction (from axis-parallel segments).
%   3) Build the affine-rectifying homography H_A that sends l'_inf to the line at infinity.
%
% Inputs:
%   - San Maurizio.jpg
%   - matfiles/clicked_points.mat   (contains pts)
%   - matfiles/clicked_points2.mat  (contains pts2)
%     (These are manually clicked image points used to define the required segments.)
%
% Outputs:
%   - matfiles/affine_rectification.mat (H_A, l_inf, v_vertical, v_perp, v_axis)
%
% Notes:
%   This script also produces visual plots to verify the construction.

close all; clear; clc;

%% 0) Paths
baseDir = fileparts(mfilename('fullpath'));
matDir  = fullfile(baseDir, 'matfiles');
if exist(matDir, 'dir') ~= 7, mkdir(matDir); end

%% 1) Load image
I = imread('San Maurizio.jpg');
figure('Color','w'); imshow(I); title('Original');

%% 2) Load clicked points (manual input)
S1 = load(fullfile(matDir, 'clicked_points.mat'));   % provides pts
S2 = load(fullfile(matDir, 'clicked_points2.mat'));  % provides pts2
pts  = S1.pts;
pts2 = S2.pts2;

% Build homogeneous points [x; y; 1]
c = [pts(3,1);  pts(3,2);  1];
d = [pts(4,1);  pts(4,2);  1];
e = [pts(5,1);  pts(5,2);  1];
f = [pts(6,1);  pts(6,2);  1];

p    = [pts2(1,1); pts2(1,2); 1];
q    = [pts2(2,1); pts2(2,2); 1];
r    = [pts2(3,1); pts2(3,2); 1];
s_pt = [pts2(4,1); pts2(4,2); 1];

% Plot styling
FNT_SZ = 15; % font size
MSZ    = 2;  % marker size


%% 3) Plot clicked points (for reference)
figure(1); clf;          % open figure 1 and clear it
imshow(I); hold on;      % show image and keep it active

P = [c d e f p q r s_pt];
lbl = {'c','d','e','f','p','q','r','s'};
for k = 1:numel(lbl)
    plot(P(1,k), P(2,k), 'ro', 'MarkerSize', MSZ, 'LineWidth', 2);
    text(P(1,k), P(2,k), lbl{k}, 'FontSize', FNT_SZ, 'Color', 'r');
end


%% 4) Part 1.1 — Vanishing line of a plane perpendicular to the cylinder axis
% We use two direction families lying on that plane:
%   - vertical direction (columns / pilasters)
%   - across-nave direction (white segments, ⟂ cylinder axis)

% Image lines for vertical direction
vlcd = cross(c, d);   % line through c-d
vlef = cross(e, f);   % line through e'i

% Image lines for across-nave direction (⊥ cylinder axis)
hlqp = cross(q, p); % line through q-p
hlrs = cross(r, s_pt); % line through r-s_pt

% Vanishing points
v_vertical = cross(vlcd, vlef);
v_vertical = v_vertical / v_vertical(3);

v_perp = cross(hlqp, hlrs);
v_perp = v_perp / v_perp(3);

% Print vanishing points (pixel coords)
fprintf('\n=== Vanishing points (Part 1.1) ===\n');
fprintf('v_v (vertical)      = [%.3f, %.3f]  (homog: [%.6g %.6g %.6g]^T)\n', ...
    v_vertical(1), v_vertical(2), v_vertical(1), v_vertical(2), v_vertical(3));
fprintf('v_p (across-nave ⟂) = [%.3f, %.3f]  (homog: [%.6g %.6g %.6g]^T)\n', ...
    v_perp(1), v_perp(2), v_perp(1), v_perp(2), v_perp(3));

% Vanishing line of the plane (line through the two vanishing points)
l_inf = cross(v_vertical, v_perp);
l_inf = l_inf / l_inf(3);

%% --- Sanity checks for Part 1.1 (useful to validate point selection) ---
% For an ideal vanishing point v of direction family, each image line L in that family satisfies L'*v = 0.
fprintf('\n=== Sanity checks (Part 1.1) ===\n');
fprintf('Vertical VP residuals (should be ~0):\n');
fprintf('  (c-d)^T v_vertical = %.3e\n', vlcd.' * v_vertical);
fprintf('  (e-f)^T v_vertical = %.3e\n', vlef.' * v_vertical);

fprintf('Across-nave (⊥ axis) VP residuals (should be ~0):\n');
fprintf('  (q-p)^T v_perp = %.3e\n', hlqp.' * v_perp);
fprintf('  (r-s_pt)^T v_perp = %.3e\n', hlrs.' * v_perp);

fprintf('Vanishing line l_inf coefficients (normalized): [%.6g %.6g %.6g]^T\n', l_inf(1), l_inf(2), l_inf(3));

%% 5) Plot Part 1.1 results (vanishing points + vanishing line)
figure; clf;
imshow(I); hold on;
set(gca, 'Color', 'w');  % white background outside the image

imgW = size(I,2);
imgH = size(I,1);

% Normalize (ensure v(3)=1 so coordinates are pixel-like)
v_vertical = v_vertical / v_vertical(3);
v_perp     = v_perp / v_perp(3);

vx1 = v_vertical(1); vy1 = v_vertical(2);
vx2 = v_perp(1);     vy2 = v_perp(2);

% --- Expand axes so vanishing points outside the image are visible ---
x_all = [1, imgW, vx1, vx2];
y_all = [1, imgH, vy1, vy2];
dx = max(x_all) - min(x_all);
dy = max(y_all) - min(y_all);
x_pad = max(200, 0.08 * dx);
y_pad = max(200, 0.08 * dy);
xlim([min(x_all) - x_pad, max(x_all) + x_pad]);
ylim([min(y_all) - y_pad, max(y_all) + y_pad]);
axis image; % keep square pixels / correct geometry

% --- Helper: draw an (infinite) projective line across current x-limits ---
draw_line_xlims = @(L, style, color, lw) ...
    plot(get(gca,'XLim'), ...
         -(L(1)*get(gca,'XLim') + L(3)) / L(2), ...
         'LineStyle', style, 'Color', color, 'LineWidth', lw);

% --- Plot the measured line SEGMENTS used (solid blue) ---
plot([c(1) d(1)], [c(2) d(2)], 'b-', 'LineWidth', 1);
plot([e(1) f(1)], [e(2) f(2)], 'b-', 'LineWidth', 1);
plot([q(1) p(1)], [q(2) p(2)], 'b-', 'LineWidth', 1);
plot([r(1) s_pt(1)], [r(2) s_pt(2)], 'b-', 'LineWidth', 1);

% --- Plot used points with labels (optional but helpful) ---
pts_used = {c,'c'; d,'d'; e,'e'; f,'f'; p,'p'; q,'q'; r,'r'; s_pt,'s'};
for ii = 1:size(pts_used,1)
    pt = pts_used{ii,1};
    label = pts_used{ii,2};
    plot(pt(1), pt(2), 'bo', 'MarkerSize', MSZ, 'LineWidth', 1);
    text(pt(1)+5, pt(2)+5, label, 'FontSize', FNT_SZ, 'Color', 'b');
end

% --- Plot vanishing points ---
plot(vx1, vy1, 'bx', 'MarkerSize', 12, 'LineWidth', 1.25);
text(vx1 + 40, vy1, 'v_v', 'Color', 'b', 'FontSize', FNT_SZ);

plot(vx2, vy2, 'bx', 'MarkerSize', 12, 'LineWidth', 1.25);
text(vx2 + 40, vy2, 'v_p', 'Color', 'b', 'FontSize', FNT_SZ);

% --- Dashed connections: segment endpoints -> corresponding vanishing point ---
plot([c(1) vx1], [c(2) vy1], 'b--', 'LineWidth', 1);
plot([d(1) vx1], [d(2) vy1], 'b--', 'LineWidth', 1);
plot([e(1) vx1], [e(2) vy1], 'b--', 'LineWidth', 1);
plot([f(1) vx1], [f(2) vy1], 'b--', 'LineWidth', 1);

plot([p(1) vx2], [p(2) vy2], 'b--', 'LineWidth', 1);
plot([q(1) vx2], [q(2) vy2], 'b--', 'LineWidth', 1);
plot([r(1) vx2], [r(2) vy2], 'b--', 'LineWidth', 1);
plot([s_pt(1) vx2], [s_pt(2) vy2], 'b--', 'LineWidth', 1);

% --- Vanishing line (solid yellow) ---
plot([vx1 vx2], [vy1 vy2], 'y-', 'LineWidth', 1.25);

% Label vanishing line as l_inf (with infinity symbol)
v12 = [vx2 - vx1, vy2 - vy1];
if norm(v12) > 1e-9
    n12 = [-v12(2), v12(1)] / norm(v12);   % unit normal for offset
else
    n12 = [0, -1];
end
mid12 = [(vx1 + vx2)/2, (vy1 + vy2)/2];
label_offset = 500; % pixels
text(mid12(1) + label_offset*n12(1), mid12(2) + label_offset*n12(2), ...
    '$\ell^\prime_{\infty}$', 'Color', 'y', 'FontSize', FNT_SZ, ...
    'Interpreter', 'latex', 'FontWeight', 'bold');

title('Vanishing Points and Vanishing Line Visualization');
hold off;


%% 6) Part 1.2 — Vanishing point of the cylinder axis direction
% Use two image lines known to be parallel to the cylinder axis.

lce = cross(c, e);   % axis-parallel line through c-e
lef = cross(d, f);   % axis-parallel line through d-f

v_axis = cross(lce, lef);
v_axis = v_axis / v_axis(3);

%% --- Sanity checks for Part 1.2 ---
fprintf('\n=== Sanity checks (Part 1.2) ===\n');
fprintf('Axis-direction VP residuals (should be ~0):\n');
fprintf('  (c-e)^T v_axis = %.3e\n', lce.' * v_axis);
fprintf('  (d-f)^T v_axis = %.3e\n', lef.' * v_axis);
fprintf('v_axis (pixel coords): [%.3f, %.3f, %.3f]\n', v_axis(1), v_axis(2), v_axis(3));

%% 7) Plot Part 1.2 result (axis vanishing point)
draw_big_line = @(L, color, width, x_min, x_max) ...
    plot([x_min x_max], ...
         [-(L(1)*x_min + L(3))/L(2), -(L(1)*x_max + L(3))/L(2)], ...
         color, 'LineWidth', width);

%% ===  VANISHING POINT VISUALIZATION ===

% l_ab, l_dh, v_axis, and loaded your image I

figure; clf;
imshow(I); hold on;
set(gca, 'Color', 'w');  % white background outside the image

imgW = size(I,2);
imgH = size(I,1);

% Expand axes so the vanishing point is visible (same style as previous plot)
x_all = [1, imgW, v_axis(1)];
y_all = [1, imgH, v_axis(2)];
dx = max(x_all) - min(x_all);
dy = max(y_all) - min(y_all);
x_pad = max(200, 0.08 * dx);
y_pad = max(200, 0.08 * dy);
xlim([min(x_all) - x_pad, max(x_all) + x_pad]);
ylim([min(y_all) - y_pad, max(y_all) + y_pad]);
axis image;

% --- Draw the two axis-parallel lines extended over huge canvas ---
% Plot the measured segments (solid blue)
plot([c(1) e(1)], [c(2) e(2)], 'b-', 'LineWidth', 1);
plot([d(1) f(1)], [d(2) f(2)], 'b-', 'LineWidth', 1);

% Dashed connections: endpoints -> vanishing point (same style as previous plot)
plot([c(1) v_axis(1)], [c(2) v_axis(2)], 'b--', 'LineWidth', 1);
plot([e(1) v_axis(1)], [e(2) v_axis(2)], 'b--', 'LineWidth', 1);
plot([d(1) v_axis(1)], [d(2) v_axis(2)], 'b--', 'LineWidth', 1);
plot([f(1) v_axis(1)], [f(2) v_axis(2)], 'b--', 'LineWidth', 1);

% Plot the points used (blue) with labels
axis_pts = {c,'c'; e,'e'; d,'d'; f,'f'};
for ii = 1:size(axis_pts,1)
    pt = axis_pts{ii,1};
    label = axis_pts{ii,2};
    plot(pt(1), pt(2), 'bo', 'MarkerSize', MSZ, 'LineWidth', 1);
    text(pt(1)+5, pt(2)+5, label, 'FontSize', FNT_SZ, 'Color', 'b');
end

% --- Plot the vanishing point ---
plot(v_axis(1), v_axis(2), 'bx', 'MarkerSize', 12, 'LineWidth', 1.25);
text(v_axis(1)+40, v_axis(2), 'v_{axis}', 'Color','b', 'FontSize', FNT_SZ);

% Final figure settings
title('Vanishing Point of Cylinder Axis');
hold off;

%% 8) Part 1.3 — Affine rectification (H_A)
% Construct H_A that sends the vanishing line to the line at infinity.

% Affine rectification homography
H_A = [1 0 0;
       0 1 0;
       l_inf(1) l_inf(2) l_inf(3)];

% Save for later parts (so other scripts don't recompute it)
save(fullfile(matDir, 'affine_rectification.mat'), 'H_A', 'l_inf', 'v_vertical', 'v_perp', 'v_axis');

% Print affine rectification matrix
fprintf('\n=== Affine rectification homography H_A ===\n');
disp(H_A);
H_A_norm = H_A ./ H_A(3,3);
fprintf('H_A normalized (divide by H_A(3,3)):\n');
disp(H_A_norm);

% Transform (MATLAB expects the transpose in projective2d)
tformA = projective2d(H_A');


%% 1.3.1 First check up

l_inf_check = inv(H_A') * l_inf;
l_inf_check = l_inf_check / l_inf_check(3);
fprintf('\n=== Sanity checks (Part 1.3 affine rectification) ===\n');
fprintf('l''''_inf mapped by H_A (up to scale) ~ [0 0 1]^T:\n');
fprintf('  l_inf_check = [%.6g %.6g %.6g]^T\n', l_inf_check(1), l_inf_check(2), l_inf_check(3));
fprintf('  (should have small first two components)\n');

%% Verification 2
% Points in original image
P1 = p; P2 = q;      % one line
P3 = r; P4 = s_pt;      % another parallel real line

% Transform points to affine image
P1a = H_A*P1; P1a = P1a ./ P1a(3);
P2a = H_A*P2; P2a = P2a ./ P2a(3);
P3a = H_A*P3; P3a = P3a ./ P3a(3);
P4a = H_A*P4; P4a = P4a ./ P4a(3);

% Transformed lines
L1 = cross(P1a, P2a);
L2 = cross(P3a, P4a);

% Intersection of lines (should be at infinity -> third component ~ 0)
V = cross(L1, L2);

disp('Intersection of parallel lines after affine rectification (should have V(3) ~ 0):');
disp(V / norm(V));
Vn = V / norm(V);
fprintf('  V (normalized) = [%.6g %.6g %.6g]^T\n', Vn(1), Vn(2), Vn(3));
fprintf('  |V(3)| = %.3e (closer to 0 => more parallel)\n', abs(Vn(3)));

% Angle between the two direction vectors in the affine-rectified plane (should be ~0 deg)
d12 = [P2a(1)-P1a(1); P2a(2)-P1a(2)];
d34 = [P4a(1)-P3a(1); P4a(2)-P3a(2)];
if norm(d12) > 1e-12 && norm(d34) > 1e-12
    cosang = abs(dot(d12, d34) / (norm(d12)*norm(d34)));
    cosang = max(-1, min(1, cosang));
    ang_deg = acosd(cosang);
    fprintf('  Angle between rectified directions (deg) = %.3f (should be ~0)\n', ang_deg);
end

%% Verification 3
% 1) Transformed points (WORLD coords of rectified plane)
[x1,y1] = transformPointsForward(tformA, P1(1), P1(2));
[x2,y2] = transformPointsForward(tformA, P2(1), P2(2));
[x3,y3] = transformPointsForward(tformA, P3(1), P3(2));
[x4,y4] = transformPointsForward(tformA, P4(1), P4(2));
% Also transform the vertical-direction segments (c-d and e-f)
[xc1,yc1] = transformPointsForward(tformA, c(1), c(2));
[xd1,yd1] = transformPointsForward(tformA, d(1), d(2));
[xe1,ye1] = transformPointsForward(tformA, e(1), e(2));
[xf1,yf1] = transformPointsForward(tformA, f(1), f(2));

% 2) ROI around lines (in WORLD coords)
% Include all endpoints so the ROI also contains c-d and e-f
cx = mean([x1 x2 x3 x4 xc1 xd1 xe1 xf1]);
cy = mean([y1 y2 y3 y4 yc1 yd1 ye1 yf1]);
W = 4000; H = 7500;

R_local = imref2d([H W], ...
    [cx - W/2, cx + W/2], ...
    [cy - H/2, cy + H/2]);

I_affine_local = imwarp(I, tformA, 'OutputView', R_local);

% 3) Show with reference (key)
figure;
imshow(I_affine_local, R_local); hold on;

% 4) Draw lines in WORLD coords (now they fit)
plot([x1 x2], [y1 y2], 'c-', 'LineWidth', 1.5);
plot([x3 x4], [y3 y4], 'c-', 'LineWidth', 1.5);
% Draw vertical-direction segments (should be parallel after affine rectification)
plot([xc1 xd1], [yc1 yd1], 'b-', 'LineWidth', 1.5);
plot([xe1 xf1], [ye1 yf1], 'b-', 'LineWidth', 1.5);

% Plot points + labels (same style as previous figures)
pts_aff = {
    x1,y1,'p','c';
    x2,y2,'q','c';
    x3,y3,'r','c';
    x4,y4,'s','c';
    xc1,yc1,'c','b';
    xd1,yd1,'d','b';
    xe1,ye1,'e','b';
    xf1,yf1,'f','b'
    };
for ii = 1:size(pts_aff,1)
    xx = pts_aff{ii,1};
    yy = pts_aff{ii,2};
    lab = pts_aff{ii,3};
    col = pts_aff{ii,4};
    plot(xx, yy, 'o', 'Color', col, 'MarkerSize', max(4, MSZ+2), 'LineWidth', 2);
    text(xx - 250, yy - 250, lab, 'FontSize', FNT_SZ-2, 'Color', col, 'FontWeight', 'bold');
end

title('Affine rectification (local ROI aligned)');
hold off;


