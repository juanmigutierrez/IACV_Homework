function plot_lines(L, color, lw, extendPx)
%PLOT_LINES Plot line segments returned by houghlines().
%
% Inputs:
%   L        : struct array (from houghlines), with fields .point1 and .point2
%   color    : RGB triple, e.g. [0 1 1]
%   lw       : line width (plot)
%   extendPx : optional extension for nicer visualization (pixels)
%
% Note:
%   This is only for visualization; it does not affect the geometry computations.
    if nargin < 4, extendPx = 0; end
    for i = 1:numel(L)
        p1 = double(L(i).point1(:));
        p2 = double(L(i).point2(:));
        [p1e, p2e] = extend_segment(p1, p2, extendPx);
        plot([p1e(1) p2e(1)], [p1e(2) p2e(2)], '-', 'Color', color, 'LineWidth', lw);
    end
end

