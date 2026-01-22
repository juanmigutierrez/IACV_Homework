%% PART 4 — Camera intrinsic calibration (K) from homography + vanishing points
% Goal:
%   Estimate the camera calibration matrix K (fx, fy, u0, v0) using:
%   - the plane-induced homography H (from Euclidean rectification), and
%   - orthogonality constraints between vanishing points.
%
% Inputs (from matfiles/):
%   - euclidean_rectification.mat : H_E
%   - affine_rectification.mat    : v_vertical, v_perp, v_axis
%
% Outputs (to matfiles/):
%   - calibration_K.mat containing: K, omega (IAC), H, H_E, v_vertical, v_perp, v_axis

%close all; clear; clc;   % keep commented if you run scripts sequentially

%% 0) Paths
baseDir = fileparts(mfilename('fullpath'));
matDir  = fullfile(baseDir, 'matfiles');
if exist(matDir, 'dir') ~= 7, mkdir(matDir); end

%% 1) Load inputs
% Load from matfiles so the script behaves the same every time.
try
    Se = load(fullfile(matDir, 'euclidean_rectification.mat'), 'H_E');
    H_E = Se.H_E;
catch ME
    error(['Failed to load H_E from matfiles/euclidean_rectification.mat. ' ...
           'Run hmw_3_3_euclidean_rectification.m first.\n\nOriginal error: %s'], ME.message);
end

try
    Sv = load(fullfile(matDir, 'affine_rectification.mat'), 'v_vertical', 'v_perp', 'v_axis');
    v_vertical = Sv.v_vertical;
    v_perp     = Sv.v_perp;
    v_axis     = Sv.v_axis;
catch ME
    error(['Failed to load vanishing points from matfiles/affine_rectification.mat. ' ...
           'Run hmw_1_2_vanishing_points_and_lines.m first.\n\nOriginal error: %s'], ME.message);
end

H_E = double(H_E);
v_vertical = double(v_vertical(:));
v_perp     = double(v_perp(:));
v_axis     = double(v_axis(:));

%% 2) Plane → image homography H
% H_E maps image -> plane coordinates, so the inverse maps plane -> image.
H = inv(H_E);
h1 = H(:,1);
h2 = H(:,2);

%% 3) Solve for ω (IAC) using 5 linear constraints (zero-skew model)
% We assume zero skew, so ω has the structure:
%   ω = [w11  0   w13;
%         0  w22  w23;
%        w13 w23  w33]
% Unknown vector: w = [w11 w22 w13 w23 w33]^T

% (a) Homography constraints (standard for planar calibration)
E1 = omega_bilinear_constraint(h1, h2);
E2 = omega_bilinear_constraint(h1, h1) - omega_bilinear_constraint(h2, h2);

% (b) Vanishing-point orthogonality constraints:
% If two 3D directions are orthogonal, their vanishing points satisfy v1^T ω v2 = 0.
E3 = omega_bilinear_constraint(v_vertical, v_perp);
E4 = omega_bilinear_constraint(v_vertical, v_axis);
E5 = omega_bilinear_constraint(v_perp,     v_axis);

A = [E1; E2; E3; E4; E5];
[~,~,V] = svd(A, 0);
w = V(:,end);

omega = [w(1)  0    w(3);
          0   w(2)  w(4);
         w(3) w(4)  w(5)];
omega = (omega + omega')/2;

% Normalize ω scale (so K comes out with a reasonable scale).
w11 = omega(1,1); w22 = omega(2,2); w13 = omega(1,3); w23 = omega(2,3); w33 = omega(3,3);
den = w33 - (w13^2)/w11 - (w23^2)/w22;
assert(isfinite(den) && abs(den) > 1e-12, 'Degenerate ω scaling (den≈0). Calibration unstable.');
omega = omega / den;
omega = (omega + omega')/2;

% Fix sign so ω tends to be positive definite
if det(omega) < 0
    omega = -omega;
end

%% 4) Recover K from ω via Cholesky
% omega = K^{-T} K^{-1}  =>  K = inv(chol(omega))
[U, pd_flag] = chol(omega, 'upper'); % omega = U^T U
assert(pd_flag == 0, 'omega is not positive definite. Check point selection / rectification.');
K = inv(U);
K = K / K(3,3);

% Convention: positive focal lengths
if K(1,1) < 0, K(:,1) = -K(:,1); end
if K(2,2) < 0, K(:,2) = -K(:,2); end

fx = K(1,1);
fy = K(2,2);
u0 = K(1,3);
v0 = K(2,3);

%% 5) Diagnostics / sanity
fprintf('\n=== Part 4: Intrinsic calibration from homography constraints ===\n');
fprintf('H = inv(H_E) (plane->image):\n'); disp(H);
fprintf('omega (IAC):\n'); disp(omega);
fprintf('K:\n'); disp(K);
fprintf('fx=%.6f, fy=%.6f, u0=%.6f, v0=%.6f\n', fx, fy, u0, v0);

r_h1h2 = h1.' * omega * h2;
r_eqn  = h1.' * omega * h1 - h2.' * omega * h2;
r_v12  = v_vertical.' * omega * v_perp;
r_v1a  = v_vertical.' * omega * v_axis;
r_v2a  = v_perp.'     * omega * v_axis;

fprintf('\nConstraint residuals (should be ~0):\n');
fprintf('  h1^T ω h2                     = %.3e\n', r_h1h2);
fprintf('  h1^T ω h1 - h2^T ω h2         = %.3e\n', r_eqn);
fprintf('  v_vertical^T ω v_perp         = %.3e\n', r_v12);
fprintf('  v_vertical^T ω v_axis         = %.3e\n', r_v1a);
fprintf('  v_perp^T     ω v_axis         = %.3e\n', r_v2a);

%% 6) Save results (for Part 5/6)
save(fullfile(matDir, 'calibration_K.mat'), 'K', 'omega', 'H', 'H_E', 'v_vertical', 'v_perp', 'v_axis');
fprintf('Saved: calibration_K.mat\n');

%% --- Local helper ---
function E = omega_bilinear_constraint(a, b)
% Return a row E such that E*w = a^T ω b for the zero-skew ω parameterization.
    a = a(:); b = b(:);
    xa=a(1); ya=a(2); wa=a(3);
    xb=b(1); yb=b(2); wb=b(3);
    E = [xa*xb, ya*yb, (xa*wb + wa*xb), (ya*wb + wa*yb), wa*wb];
end


