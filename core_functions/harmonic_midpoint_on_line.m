function M = harmonic_midpoint_on_line(P, Q, v_axis)
%HARMONIC_MIDPOINT_ON_LINE Harmonic midpoint on a line using a vanishing point.
%
% Inputs:
%   P, Q   : Nx2 endpoints of segments (each row is a pair of points on the same line)
%   v_axis : 3x1 vanishing point (homogeneous) that represents the "point at infinity"
%            along the cylinder axis direction
%
% Output:
%   M : Nx2 harmonic midpoints on each line (in image coordinates)
%
% Idea (in 1D along the line):
%   Parameterize points on the line as X(t) = P + t (Q-P).
%   If V is the vanishing point (point at infinity direction) and we compute its
%   parameter tV, then the harmonic midpoint corresponds to:
%       m = tV / (2*tV - 1)
%   (this comes from the harmonic division / cross-ratio constraint).
    V = v_axis(:).';
    V = V ./ V(3);
    vx = V(1); vy = V(2);

    Px = P(:,1); Py = P(:,2);
    Qx = Q(:,1); Qy = Q(:,2);

    dx = Qx - Px;
    dy = Qy - Py;
    % Choose whether we parameterize by x or y to avoid division by tiny numbers
    use_x = abs(dx) >= abs(dy);

    den = nan(size(Px));
    den(use_x) = dx(use_x);
    den(~use_x) = dy(~use_x);

    bad = abs(den) < 1e-12;
    den(bad) = nan;

    tV = nan(size(Px));
    tV(use_x)  = (vx - Px(use_x)) ./ den(use_x);
    tV(~use_x) = (vy - Py(~use_x)) ./ den(~use_x);

    % Harmonic midpoint parameter along segment PQ
    m = tV ./ (2*tV - 1);
    M = [Px + m .* dx, Py + m .* dy];
end

