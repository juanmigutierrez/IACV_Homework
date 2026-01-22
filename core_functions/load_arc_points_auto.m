function pts = load_arc_points_auto(matfile)
%LOAD_ARC_POINTS_AUTO Load arc/curve sample points from a .mat file (best effort).
%
% Input:
%   matfile : path to a .mat file containing some numeric array of points
%
% Output:
%   pts : Nx2 double array [x y]
%
% What this helper does:
%   Different scripts saved points under different variable names/shapes.
%   This function scans every variable in the .mat and picks the "best" candidate:
%   - numeric, 2D
%   - has at least 6 points
%   - either Nx2 (preferred) or 2xN (transposed)
%   - keeps the candidate with the largest number of rows
    S = load(matfile);
    f = fieldnames(S);
    best = [];
    bestScore = -inf;
    for i = 1:numel(f)
        v = S.(f{i});
        if ~isnumeric(v) || ~ismatrix(v), continue; end
        [r,c] = size(v);
        if c >= 2 && r >= 6
            cand = v(:,1:2);
        elseif r >= 2 && c >= 6
            cand = v(1:2,:).';
        else
            continue;
        end
        cand = double(cand);
        cand = cand(all(isfinite(cand),2),:);
        if size(cand,1) < 6, continue; end
        if size(cand,1) > bestScore
            bestScore = size(cand,1);
            best = cand;
        end
    end
    if isempty(best)
        error('No usable Nx2 point set inside %s', matfile);
    end
    pts = best;
end

