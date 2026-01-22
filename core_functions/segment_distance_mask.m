function M = segment_distance_mask(imSize, p1, p2, halfWidth)
%SEGMENT_DISTANCE_MASK Binary mask of pixels near a segment.
%
% Inputs:
%   imSize    : [H W]
%   p1, p2    : segment endpoints [x;y] (double)
%   halfWidth : keep pixels with distance <= halfWidth (pixels)
%
% Output:
%   M : HxW logical mask (true near the segment)
%
% Method:
%   For each pixel, project it onto the segment (clamp t to [0,1]),
%   then compute the point-to-segment distance.
    H = imSize(1); W = imSize(2);
    [X, Y] = meshgrid(1:W, 1:H);
    x = X(:); y = Y(:);

    ax = p1(1); ay = p1(2);
    bx = p2(1); by = p2(2);
    vx = bx - ax; vy = by - ay;
    vv = vx*vx + vy*vy;
    if vv < 1e-9
        M = false(H, W);
        return;
    end

    % Projection parameter along the segment (0=p1, 1=p2)
    t = ((x-ax)*vx + (y-ay)*vy) / vv;
    t = max(0, min(1, t));
    px = ax + t*vx;
    py = ay + t*vy;
    d2 = (x-px).^2 + (y-py).^2;
    M = reshape(d2 <= (halfWidth^2), [H W]);
end

