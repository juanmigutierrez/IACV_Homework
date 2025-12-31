%% ============================================================
%  PART 3 — Ellipse fitting from PARTIAL ARC (robust & correct)
%  Inputs required:
%     - I        : original image
%     - arc_pts  : Nx2 [x y] points on the arc (N >= 12 recommended)
%
%  This script can load arc points from either:
%    - arc_perp.mat   (auto-generated from arc_a.mat + arc_b.mat)
%    - arc_points2.mat (manual selection)
%
%close all; clear; clc;
if exist('arc_perp.mat','file') == 2
    load('arc_perp.mat', 'arc_pts');
    if ~exist('arc_pts','var') || size(arc_pts,2) ~= 2
        error('arc_perp.mat does not contain a valid arc_pts Nx2 variable.');
    end
    fprintf('Loaded arc points from arc_perp.mat (N=%d)\n', size(arc_pts,1));
else
    load('arc_points2.mat');
    fprintf('Loaded arc points from arc_points2.mat (N=%d)\n', size(arc_pts,1));
end

% Read image (put the file in the same folder as the sc  ript)
I = imread('San Maurizio.jpg');   % or .png if that's your file name

%% === Fit conic to arc points (used to plot FULL ellipse) ===
% 0) Extract arc samples (avoid workspace collisions with other scripts)
arc_x = arc_pts(:,1);
arc_y = arc_pts(:,2);

% 1) Fit conic C from points: x^T C x = 0
% Keep output name C (so other scripts can consume it), but avoid using
% single-letter workspace vars that collide with point names in part1_2hmw.m.
C = fit_conic_DLT(arc_x, arc_y);     % 3x3 symmetric conic matrix
C = (C + C')/2;

% Normalize (avoid crazy scale)
if abs(C(3,3)) > 1e-12
    C = C / C(3,3);
else
    C = C / norm(C(:));
end

% 2) Check if it's an ellipse (quick numerical test)
% Conic in general form: c_a*x^2 + c_b*x*y + c_c*y^2 + c_d*x + c_e*y + c_f = 0
c_a = C(1,1);
c_b = 2*C(1,2);
c_c = C(2,2);
c_d = 2*C(1,3);
c_e = 2*C(2,3);
c_f = C(3,3);

disc = c_b^2 - 4*c_a*c_c;  % ellipse if disc < 0 (in usual convention)
fprintf("Discriminant b^2 - 4ac = %.6e (ellipse expects < 0)\n", disc);

% Also inspect quadratic part definiteness
Q = C(1:2,1:2);
eigQ = eig(Q);
fprintf("eig(Q) = [%.3e, %.3e] (ellipse expects same sign)\n", eigQ(1), eigQ(2));

% 4) (Optional) quantify fit error (algebraic residuals)
Xh = [arc_x arc_y ones(size(arc_x))];  % Nx3
res = sum((Xh*C).*Xh, 2);              % xi^T C xi
fprintf("Mean |x^T C x| = %.3e\n", mean(abs(res)));
fprintf("Median |x^T C x| = %.3e\n", median(abs(res)));

%% ===== Helper: conic fit by SVD (DLT) =====
function C = fit_conic_DLT(x, y)
    x = x(:); y = y(:);

    % Normalize points for numerical stability (VERY important)
    [xn, yn, T] = normalize_2d_points(x, y);

    % Design matrix for conic
    D = [xn.^2, xn.*yn, yn.^2, xn, yn, ones(size(xn))];

    % Solve D*p = 0 by SVD
    [~,~,V] = svd(D, 0);
    p = V(:,end);

    % Build conic matrix in normalized coords
    a=p(1); b=p(2); c=p(3); d=p(4); e=p(5); f=p(6);
    Cn = [a, b/2, d/2;
          b/2, c, e/2;
          d/2, e/2, f];

    % Denormalize: C = T' * Cn * T
    C = T' * Cn * T;
end

function [xn, yn, T] = normalize_2d_points(x, y)
    % Hartley normalization: mean 0, average distance sqrt(2)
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

%% === Plot FULL ellipse from conic C on original image ===

figure; imshow(I); hold on; axis on;
title('Full ellipse from fitted conic');

% Plot arc points
plot(arc_x, arc_y, 'y.', 'MarkerSize', 12);

% Define a BIG domain (important!)
xmin = 1; xmax = size(I,2);
ymin = 1; ymax = size(I,1);

[Xg, Yg] = meshgrid(linspace(xmin,xmax,1200), ...
                    linspace(ymin,ymax,1200));

F = c_a*Xg.^2 + c_b*Xg.*Yg + c_c*Yg.^2 + c_d*Xg + c_e*Yg + c_f;

% Plot full ellipse
contour(Xg, Yg, F, [0 0], 'r-', 'LineWidth', 2);

lgd = legend({'arc pts','full ellipse'}, 'Location','best');
set(lgd, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k');
hold off;
