%% PART 3.2 — Fit conic (ellipse) to the perpendicular-arc points
% Goal:
%   Fit a conic C to the midpoint points from Part 3.1:
%     x^T C x = 0
%   This conic is later used for the metric upgrade (ellipse -> circle).
%
% Inputs (from matfiles/):
%   - arc_perp.mat (contains arc_pts)
%   - San Maurizio.jpg (only for plotting)
%
% Outputs (to matfiles/):
%   - perp_conic.mat (contains C_img, the 3x3 conic matrix in image coordinates)

%% 0) Paths + load data
baseDir = fileparts(mfilename('fullpath'));
matDir  = fullfile(baseDir, 'matfiles');
if exist(matDir, 'dir') ~= 7, mkdir(matDir); end

S = load(fullfile(matDir, 'arc_perp.mat'), 'arc_pts');
arc_pts = S.arc_pts;

I = imread('San Maurizio.jpg');  % used only for visualization

%% 1) Extract arc samples
arc_x = arc_pts(:,1);
arc_y = arc_pts(:,2);

%% 2) Fit conic with DLT (x^T C x = 0)
C = fit_conic_DLT(arc_x, arc_y);   % 3x3 symmetric conic matrix
C = (C + C')/2;

% Normalize scale (conics are defined up to a scale factor)
if abs(C(3,3)) > 1e-12
    C = C / C(3,3);
else
    C = C / norm(C(:));
end

%% 3) Save for next scripts
C_img = C;
save(fullfile(matDir, 'perp_conic.mat'), 'C_img');
fprintf("Saved: %s\n", fullfile(matDir, 'perp_conic.mat'));

%% 4) Quick checks (is it an ellipse? is the fit reasonable?)
% Conic in general form:
%   c_a x^2 + c_b x y + c_c y^2 + c_d x + c_e y + c_f = 0
c_a = C(1,1);
c_b = 2*C(1,2);
c_c = C(2,2);
c_d = 2*C(1,3);
c_e = 2*C(2,3);
c_f = C(3,3);

disc = c_b^2 - 4*c_a*c_c;  % ellipse expects disc < 0
fprintf("Discriminant b^2 - 4ac = %.6e (ellipse expects < 0)\n", disc);

% Quadratic part should have eigenvalues with the same sign for an ellipse-like shape
Q = C(1:2,1:2);
eigQ = eig(Q);
fprintf("eig(Q) = [%.3e, %.3e] (ellipse expects same sign)\n", eigQ(1), eigQ(2));

% Algebraic residuals (not a geometric distance, but useful as a quick sanity check)
Xh  = [arc_x arc_y ones(size(arc_x))]; % Nx3 homogeneous points
res = sum((Xh*C).*Xh, 2);              % xi^T C xi
fprintf("Mean |x^T C x| = %.3e\n", mean(abs(res)));
fprintf("Median |x^T C x| = %.3e\n", median(abs(res)));

%% ===== Helper: conic fit by SVD (DLT) =====
function C = fit_conic_DLT(x, y)
    x = x(:); y = y(:);

    % Normalize points for numerical stability (Hartley normalization)
    [xn, yn, T] = normalize_2d_points(x, y);

    % Design matrix for conic D*p = 0
    D = [xn.^2, xn.*yn, yn.^2, xn, yn, ones(size(xn))];

    % Solve D*p = 0 by SVD (take smallest singular vector)
    [~,~,V] = svd(D, 0);
    p = V(:,end);

    % Build conic matrix in normalized coordinates
    a=p(1); b=p(2); c=p(3); d=p(4); e=p(5); f=p(6);
    Cn = [a, b/2, d/2;
          b/2, c, e/2;
          d/2, e/2, f];

    % Denormalize: C = T' * Cn * T
    C = T' * Cn * T;
end

function [xn, yn, T] = normalize_2d_points(x, y)
    % Hartley normalization: centroid -> 0, average distance -> sqrt(2)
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

%% 5) Plot fitted conic on the original image (visual check)

figure; imshow(I); hold on; axis on;
title('Full ellipse from fitted conic');

% Plot arc points
plot(arc_x, arc_y, 'y.', 'MarkerSize', 12);

% Define a dense grid over the image to draw the implicit conic F(x,y)=0
xmin = 1; xmax = size(I,2);
ymin = 1; ymax = size(I,1);

[Xg, Yg] = meshgrid(linspace(xmin,xmax,1200), ...
                    linspace(ymin,ymax,1200));

F = c_a*Xg.^2 + c_b*Xg.*Yg + c_c*Yg.^2 + c_d*Xg + c_e*Yg + c_f;

% Plot conic contour (F=0)
contour(Xg, Yg, F, [0 0], 'r-', 'LineWidth', 2);

lgd = legend({'arc pts','full ellipse'}, 'Location','best');
set(lgd, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k');
hold off;
