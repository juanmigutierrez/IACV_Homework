%% compute_perp_arc_from_ab.m
% Build a point set approximating the arc on a plane perpendicular to the cylinder axis,
% using the already-clicked diagonal arcs stored in arc_a.mat and arc_b.mat.
%
% Key idea (practical + consistent with the statement):
% - The cylinder axis direction has vanishing point v_axis.
% - For a point P on arc A, the 3D line through P parallel to the axis projects to the
%   image line L = P x v_axis.
% - Intersect that line with arc B to obtain the corresponding point on B.
% - EXPLICIT SYMMETRY USE:
%     In 3D, for each generator line (parallel to the cylinder axis), the two intersection
%     points with planes π_i and π_j (your arcs A and B) are symmetric w.r.t the midpoint
%     plane π_ij (the plane halfway between π_i and π_j, perpendicular to the axis).
%     Therefore the 3D midpoint M_3D of the pair (P_3D, Q_3D) lies on π_ij.
%
%     Under perspective projection, the *Euclidean pixel midpoint* (P+Q)/2 is NOT the
%     correct image of the 3D midpoint in general. The correct construction on the
%     image line uses the vanishing point v_axis (which is the image of the point at
%     infinity of that axis direction):
%
%         cross-ratio(P, Q; M, v_axis) = -1
%
%     i.e. M is the HARMONIC CONJUGATE of v_axis w.r.t (P,Q). This is the projectively
%     correct image of the affine midpoint along that direction.
%
%     We implement this harmonic midpoint explicitly below, making the symmetry
%     assumption/usage explicit in the code.
%
% Outputs:
%   - arc_perp.mat containing:
%       arc_perp_pts : Nx2 points (recommended to feed into conic fitting)
%       arc_pts      : alias for compatibility with existing scripts
%
% Notes:
%   - This is a geometry-informed heuristic; if the matching is poor, increase sampling
%     or re-click arc_a/arc_b with consistent coverage.

%close all; clear; clc;

% --- Inputs ---
img_file = 'San Maurizio.jpg';   % only used for visualization
fileA = 'arc_a.mat';
fileB = 'arc_b.mat';
clicked_file = 'clicked_points.mat'; % used to compute v_axis (from points c,d,e,f)

% --- Parameters ---
NsampA = 120;      % samples taken along arc A (more -> smoother)
NsampB_dense = 3000; % dense sampling of arc B for robust intersections
max_abs_line_resid = 3.0; % px: keep only matches close to intersection
do_plot = true;
use_harmonic_midpoint = true; % <-- explicit symmetry: true = midpoint via v_axis (recommended)

% Extra visualization to "exemplify the process" (Steps 2–4 in your report)
do_plot_steps = true;     % show a few correspondences (P,Q) and harmonic midpoint M
N_show_steps = 10;        % number of example generator-lines to draw (keep small to avoid clutter)

% 1) Load arc point sets
arcA = load_arc_points_auto(fileA);
arcB = load_arc_points_auto(fileB);

% 2) Compute v_axis from clicked_points.mat (same logic as part1_2hmw.m)
v_axis = compute_v_axis_from_clicked(clicked_file);

% 3) Parameterize/spline arcs and sample
[xA, yA] = sample_spline_by_arclen(arcA, NsampA);
[xBd, yBd] = sample_spline_by_arclen(arcB, NsampB_dense);
XBd_h = [xBd(:) yBd(:) ones(numel(xBd),1)];

% 4) For each sample on A, intersect line (P x v_axis) with dense polyline on B
ptsB_match = nan(NsampA, 2);
resid = nan(NsampA, 1);
for i = 1:NsampA
    P = [xA(i); yA(i); 1];
    L = cross(P, v_axis);
    L = L ./ hypot(L(1), L(2)); % normalize for distance-like residual

    d = XBd_h * L;              % signed "distance" to the line for each dense B sample
    [p_int, r] = line_polyline_intersection_1d(xBd, yBd, d);
    ptsB_match(i,:) = p_int;
    resid(i) = r;
end

% 5) Keep only good matches (optional but helps stability)
good = isfinite(resid) & resid <= max_abs_line_resid & all(isfinite(ptsB_match),2);
xA = xA(good); yA = yA(good);
ptsB_match = ptsB_match(good,:);
resid = resid(good);

% 6) Build "perpendicular arc" points using symmetry (midpoints on generator lines)
PA = [xA(:) yA(:)];
PB = ptsB_match;
if use_harmonic_midpoint
    % Projectively-correct midpoint along the axis direction using v_axis:
    % (P,Q;M,v_axis) = -1  =>  M = harmonic_conjugate(P,Q,v_axis)
    arc_perp_pts = harmonic_midpoint_on_line(PA, PB, v_axis);
else
    % Simple pixel midpoint (heuristic; less correct under perspective)
    arc_perp_pts = 0.5 * (PA + PB); %#ok<UNRCH>
end

% Compatibility alias used by fit_arc_conic.m
arc_pts = arc_perp_pts; 
save('arc_perp.mat', 'arc_perp_pts', 'arc_pts', 'resid');
fprintf('Saved %d perp-arc points to arc_perp.mat (mean match resid=%.3f px)\n', ...
    size(arc_perp_pts,1), mean(resid,'omitnan'));

% 7) Optional visualization
if do_plot && exist(img_file,'file') == 2
    I = imread(img_file);
    figure; imshow(I); hold on; axis on;
    title('Arc A (red), Arc B (green), matched perp-arc (yellow)');
    plot(arcA(:,1), arcA(:,2), 'r.', 'MarkerSize', 10);
    plot(arcB(:,1), arcB(:,2), 'g.', 'MarkerSize', 10);
    plot(arc_perp_pts(:,1), arc_perp_pts(:,2), 'y.', 'MarkerSize', 12);
    plot(v_axis(1)/v_axis(3), v_axis(2)/v_axis(3), 'cx', 'MarkerSize', 10, 'LineWidth', 2);
    lgd = legend({'arc A','arc B','arc perp (mid)','v_{axis}'}, 'Location','best');
    set(lgd, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k');
    hold off;
end

% 7b) Step-by-step visualization (report-ready): show a few (P,Q) matches and harmonic midpoints
% Step 2: For each sampled P on arc A, draw the line through P and v_axis; intersect with arc B to get Q.
% Step 4: On that same line, compute M such that CR(P,Q;M,v_axis) = -1 (harmonic midpoint).
if do_plot_steps && exist(img_file,'file') == 2
    I = imread(img_file);
    figure('Name','Perp-arc construction (steps)'); imshow(I); hold on; axis on;
    title('Perp-arc construction: P\rightarrowQ (intersection) and harmonic midpoint M');

    % Base layers
    plot(arcA(:,1), arcA(:,2), 'r.', 'MarkerSize', 10);
    plot(arcB(:,1), arcB(:,2), 'g.', 'MarkerSize', 10);
    plot(v_axis(1)/v_axis(3), v_axis(2)/v_axis(3), 'cx', 'MarkerSize', 10, 'LineWidth', 2);

    % Show a small subset of correspondences to avoid clutter
    n = size(PA,1);
    if n > 0
        idx = unique(round(linspace(1, n, min(N_show_steps, n))));
        V = v_axis(:); V = V ./ V(3);

        for k = 1:numel(idx)
            i = idx(k);
            P = [PA(i,1); PA(i,2); 1];
            Q = [PB(i,1); PB(i,2); 1];
            M = [arc_perp_pts(i,1); arc_perp_pts(i,2); 1];

            % Generator line (image of 3D direction parallel to axis): L = P x v_axis
            % Draw as dashed cyan between P and Q (same underlying line).
            plot([P(1) Q(1)], [P(2) Q(2)], 'c--', 'LineWidth', 1);

            % Mark P, Q, M
            plot(P(1), P(2), 'ro', 'MarkerSize', 5, 'LineWidth', 1);
            plot(Q(1), Q(2), 'go', 'MarkerSize', 5, 'LineWidth', 1);
            plot(M(1), M(2), 'yo', 'MarkerSize', 5, 'LineWidth', 1.25);

            % Connect endpoints to the vanishing point (visual cue of the axis direction)
            plot([P(1) V(1)], [P(2) V(2)], 'b--', 'LineWidth', 0.75);
            plot([Q(1) V(1)], [Q(2) V(2)], 'b--', 'LineWidth', 0.75);
        end
    end

    % Overlay the full midpoint set (resulting perpendicular arc samples)
    plot(arc_perp_pts(:,1), arc_perp_pts(:,2), 'y.', 'MarkerSize', 12);

    lgd = legend({'arc A','arc B','v_{axis}','generator lines (examples)','P on A','Q on B','M (harmonic midpoint)','to v_{axis}','arc perp (all M)'}, ...
        'Location','best');
    set(lgd, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k');
    hold off;
end

%% --- local helpers ---
function pts = load_arc_points_auto(matfile)
    S = load(matfile);
    f = fieldnames(S);
    best = [];
    bestScore = -inf;
    for i = 1:numel(f)
        v = S.(f{i});
        if ~isnumeric(v) || ~ismatrix(v), continue; end
        [r,c] = size(v);
        cand = [];
        if c >= 2 && r >= 6
            cand = v(:,1:2);
        elseif r >= 2 && c >= 6
            cand = v(1:2,:).';
        end
        if isempty(cand), continue; end
        cand = double(cand);
        cand = cand(all(isfinite(cand),2),:);
        if size(cand,1) < 6, continue; end
        % prefer larger sets
        score = size(cand,1);
        if score > bestScore
            bestScore = score;
            best = cand;
        end
    end
    if isempty(best)
        error('Could not find a usable Nx2 point set inside %s', matfile);
    end
    pts = best;
end

function v_axis = compute_v_axis_from_clicked(clicked_file)
    assert(exist(clicked_file,'file')==2, 'Missing %s', clicked_file);
    S = load(clicked_file);
    assert(isfield(S,'pts'), 'Expected variable ''pts'' inside %s', clicked_file);
    pts = S.pts;
    assert(size(pts,1) >= 6 && size(pts,2) >= 2, 'clicked_points.mat: pts must contain at least 6 points [x y]');
    c = [pts(3,1); pts(3,2); 1];
    d = [pts(4,1); pts(4,2); 1];
    e = [pts(5,1); pts(5,2); 1];
    f = [pts(6,1); pts(6,2); 1];

    lce = cross(c, e);
    ldf = cross(d, f);
    v_axis = cross(lce, ldf);
    if abs(v_axis(3)) < 1e-9
        error('v_axis at infinity or unstable (v_axis(3)≈0). Check clicked points c,d,e,f.');
    end
    v_axis = v_axis / v_axis(3);
end

function [xs, ys] = sample_spline_by_arclen(pts, N)
    % assumes pts are in click-order; reparam by cumulative arc length
    x = pts(:,1); y = pts(:,2);
    ds = hypot(diff(x), diff(y));
    s = [0; cumsum(ds)];
    if s(end) < 1e-9
        error('Degenerate arc point set (near-zero length).');
    end
    t = s / s(end);
    tq = linspace(0,1,N);
    xs = interp1(t, x, tq, 'pchip');
    ys = interp1(t, y, tq, 'pchip');
end

function [p_int, resid] = line_polyline_intersection_1d(x, y, signedDist)
    % Given a polyline (x,y) and signed distances to a line at each vertex,
    % find an approximate intersection point by locating a sign change and interpolating.
    sd = signedDist(:);
    x = x(:); y = y(:);
    idx = find(sd(1:end-1) == 0, 1, 'first');
    if ~isempty(idx)
        p_int = [x(idx), y(idx)];
        resid = 0;
        return;
    end
    sgn = sign(sd);
    k = find(sgn(1:end-1).*sgn(2:end) < 0, 1, 'first'); % first sign change
    if ~isempty(k)
        % linear interpolation between vertices k and k+1
        a = sd(k); b = sd(k+1);
        t = a / (a - b); % where it crosses zero
        p_int = [(1-t)*x(k) + t*x(k+1), (1-t)*y(k) + t*y(k+1)];
        resid = 0;
        return;
    end
    % Fallback: closest point to the line
    [resid, kmin] = min(abs(sd));
    p_int = [x(kmin), y(kmin)];
end

function M = harmonic_midpoint_on_line(P, Q, v_axis)
    % Compute projective image of the 3D midpoint along a fixed direction whose
    % vanishing point is v_axis, using harmonic conjugacy:
    %
    %   cross-ratio(P,Q;M,V) = -1,  where V = v_axis on the same image line.
    %
    % Inputs:
    %   P,Q : Nx2 corresponding points (assumed collinear with V per-row)
    %   v_axis : 3x1 vanishing point (homogeneous)
    %
    % Output:
    %   M : Nx2 points (harmonic midpoints)
    V = v_axis(:).';
    V = V ./ V(3);
    vx = V(1); vy = V(2);

    Px = P(:,1); Py = P(:,2);
    Qx = Q(:,1); Qy = Q(:,2);

    % Choose a stable 1D parameterization per row using the dominant component
    dx = Qx - Px;
    dy = Qy - Py;
    use_x = abs(dx) >= abs(dy);

    tV = nan(size(Px));
    den = nan(size(Px));

    % Parameter t such that X(t) = P + t*(Q-P), with P->t=0, Q->t=1.
    den(use_x) = dx(use_x);
    den(~use_x) = dy(~use_x);

    % Avoid divide-by-zero
    bad = abs(den) < 1e-12;
    den(bad) = nan;

    tV(use_x)  = (vx - Px(use_x)) ./ den(use_x);
    tV(~use_x) = (vy - Py(~use_x)) ./ den(~use_x);

    % In this coordinate, cross-ratio(0,1;m,tV) = -1 gives:
    %   m = tV / (2*tV - 1)
    m = tV ./ (2*tV - 1);

    Mx = Px + m .* dx;
    My = Py + m .* dy;

    M = [Mx, My];
end


