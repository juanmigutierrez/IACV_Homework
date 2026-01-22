function [p_int, resid] = line_polyline_intersection_1d(x, y, signedDist)
%LINE_POLYLINE_INTERSECTION_1D Approximate intersection of a line with a polyline.
%
% Inputs:
%   x, y       : polyline samples (same length)
%   signedDist : signed distance of each sample to the line (same length)
%                (positive on one side, negative on the other)
%
% Outputs:
%   p_int : 1x2 estimated intersection point [x y]
%   resid : |signedDist| at the chosen point (0 if we found a sign change)
%
% Method:
%   - If any vertex lies exactly on the line => return it.
%   - Else, find the first edge where signedDist changes sign and interpolate.
%   - If no sign change exists, return the closest vertex (smallest |signedDist|).
    sd = signedDist(:);
    x = x(:); y = y(:);

    idx = find(sd(1:end-1) == 0, 1, 'first');
    if ~isempty(idx)
        p_int = [x(idx), y(idx)];
        resid = 0;
        return;
    end

    sgn = sign(sd);
    k = find(sgn(1:end-1).*sgn(2:end) < 0, 1, 'first');
    if ~isempty(k)
        a = sd(k); b = sd(k+1);
        % Linear interpolation between vertices k and k+1 where sd crosses 0
        t = a / (a - b);
        p_int = [(1-t)*x(k) + t*x(k+1), (1-t)*y(k) + t*y(k+1)];
        resid = 0;
        return;
    end

    [resid, kmin] = min(abs(sd));
    p_int = [x(kmin), y(kmin)];
end

