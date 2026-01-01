%% PART 4 — Intrinsic calibration (K) from homography + vanishing points
% Inputs (workspace): H_E, v_vertical, v_perp, v_axis
% Output: K (+ omega, H) saved to calibration_K.mat

%close all; clear; clc;

H_E = double(H_E);
v_vertical = double(v_vertical(:));
v_perp     = double(v_perp(:));
v_axis     = double(v_axis(:));

%% 1) Plane→image homography H
% H_E maps image -> plane, so plane->image is inv(H_E).
H = inv(H_E);
h1 = H(:,1);
h2 = H(:,2);

%% 2) Solve for ω (IAC) with 5 linear constraints (zero skew model)
% ω = [w11  0   w13;
%      0   w22  w23;
%      w13 w23  w33]
% unknown vector: w = [w11 w22 w13 w23 w33]^T

% Homography constraints
E1 = omega_bilinear_constraint(h1, h2);
E2 = omega_bilinear_constraint(h1, h1) - omega_bilinear_constraint(h2, h2);

% Vanishing-point orthogonality constraints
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

% Normalize ω scale (zero-skew model).
w11 = omega(1,1); w22 = omega(2,2); w13 = omega(1,3); w23 = omega(2,3); w33 = omega(3,3);
den = w33 - (w13^2)/w11 - (w23^2)/w22;
assert(isfinite(den) && abs(den) > 1e-12, 'Degenerate ω scaling (den≈0). Calibration unstable.');
omega = omega / den;
omega = (omega + omega')/2;

% Fix sign so ω tends to be PD
if det(omega) < 0
    omega = -omega;
end

%% 3) Recover K from ω via Cholesky (K = (chol(ω))^{-1})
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

%% 4) Diagnostics / sanity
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

%% 5) Save
save('calibration_K.mat', 'K', 'omega', 'H', 'H_E', 'v_vertical', 'v_perp', 'v_axis');
fprintf('Saved: calibration_K.mat\n');

%% --- Local helper ---
function E = omega_bilinear_constraint(a, b)
% Return row E such that E*w = a^T ω b (zero-skew ω parameterization).
    a = a(:); b = b(:);
    xa=a(1); ya=a(2); wa=a(3);
    xb=b(1); yb=b(2); wb=b(3);
    E = [xa*xb, ya*yb, (xa*wb + wa*xb), (ya*wb + wa*yb), wa*wb];
end


