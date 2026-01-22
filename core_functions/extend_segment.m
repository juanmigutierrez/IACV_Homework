function [p1e, p2e] = extend_segment(p1, p2, extendPx)
%EXTEND_SEGMENT Extend a 2D segment by extendPx pixels (for plotting/masking).
%
% Inputs:
%   p1, p2   : 2x1 (or 2xN) endpoints (typically column vectors [x;y])
%   extendPx : extension length in pixels (>=0)
%
% Outputs:
%   p1e, p2e : extended endpoints (same shape as p1/p2)
%
% How it works:
%   We compute the unit direction v = (p2-p1)/||p2-p1|| and extend both sides:
%     p1e = p1 - extendPx * v
%     p2e = p2 + extendPx * v
    v = p2 - p1;
    nv = norm(v);
    if nv < 1e-9 || extendPx <= 0
        p1e = p1;
        p2e = p2;
        return;
    end
    v = v / nv;
    p1e = p1 - extendPx * v;
    p2e = p2 + extendPx * v;
end

