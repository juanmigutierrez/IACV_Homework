function nl = nonlinearity_score(pts_xy)
%NONLINEARITY_SCORE Quick score for "how curved" a set of points is.
%
% Input:
%   pts_xy : Nx2 points (x,y)
%
% Output:
%   nl : scalar in [0,1] (roughly)
%        - near 0  => points are almost collinear
%        - larger  => points deviate more from a best-fit line
%
% Method:
%   PCA on the centered coordinates. If ev(1) and ev(2) are the 2 eigenvalues
%   (variances along principal axes), then ev(2)/(ev(1)+ev(2)) measures the
%   variance "orthogonal" to the dominant direction.
    mu = mean(pts_xy, 1);
    X = pts_xy - mu;
    C = (X.'*X) / max(1, size(X,1)-1);
    [~, D] = eig(C);
    ev = diag(D);
    ev = sort(ev, 'descend'); % ev(1) >= ev(2)
    if numel(ev) < 2
        nl = 0;
        return;
    end
    total = max(1e-12, ev(1) + ev(2));
    residual = max(0, ev(2));
    nl = residual / total;
end

