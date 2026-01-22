function [xs, ys] = sample_spline_by_arclen(pts, N)
%SAMPLE_SPLINE_BY_ARCLEN Resample a polyline by (approx.) equal arc-length steps.
%
% Inputs:
%   pts : Nx2 polyline points [x y]
%   N   : number of samples to return
%
% Outputs:
%   xs, ys : 1xN sampled coordinates along the curve
%
% Notes:
%   - This is not a "true" spline by geometric arc-length. We compute cumulative
%     chord-length s and use it as a parameter.
%   - We use PCHIP interpolation to avoid strong overshoots compared to a cubic spline.
    x = pts(:,1); y = pts(:,2);
    ds = hypot(diff(x), diff(y));
    s = [0; cumsum(ds)];
    if s(end) < 1e-9
        error('Degenerate point set (near-zero length).');
    end
    t = s / s(end);
    tq = linspace(0,1,N);
    xs = interp1(t, x, tq, 'pchip');
    ys = interp1(t, y, tq, 'pchip');
end

