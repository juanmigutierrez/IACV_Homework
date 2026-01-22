%% PART 3.1 — Build "perpendicular arc" points from arcs A and B
% Goal:
%   Construct a set of points that lie on a plane perpendicular to the cylinder axis.
%   In the theory, these points are obtained as harmonic midpoints between two symmetric arcs.
%
% Inputs (from matfiles/):
%   - arc_a.mat, arc_b.mat        (points of one arc from family A and one from family B)
%   - clicked_points.mat          (used to compute v_axis)
%   - San Maurizio.jpg            (only for visualization)
%
% Output (to matfiles/):
%   - arc_perp.mat containing:
%       arc_perp_pts : Nx2 midpoint points M = [x y]
%       arc_pts      : alias (used by the next script for conic fitting)
%       resid        : intersection residuals (distance-to-line, in px)
%
% Main idea (simple):
%   1) Sample points P on arc A.
%   2) For each P, draw the line through P in the axis direction: L = P x v_axis.
%   3) Intersect L with arc B to get the matching point Q.
%   4) Compute the harmonic midpoint M on that same line (projective midpoint).

%close all; clear; clc;   % keep commented if you run scripts sequentially

baseDir = fileparts(mfilename('fullpath'));
addpath(fullfile(baseDir, 'core_functions'));
matDir = fullfile(baseDir, 'matfiles');
if exist(matDir, 'dir') ~= 7, mkdir(matDir); end

%% 0) Inputs / parameters
img_file = 'San Maurizio.jpg';   % only used for visualization
fileA = fullfile(matDir, 'arc_a.mat');
fileB = fullfile(matDir, 'arc_b.mat');
clicked_file = fullfile(matDir, 'clicked_points.mat'); % used to compute v_axis (from points c,d,e,f)

% Sampling / matching parameters
NsampA = 120;      % samples taken along arc A (more -> smoother)
NsampB_dense = 3000; % dense sampling of arc B for robust intersections
max_abs_line_resid = 3.0; % px: keep only matches close to intersection

% Visualization (optional)
do_plot_steps = true;     % show a few correspondences (P,Q) and harmonic midpoint M
N_show_steps = 10;        % number of example generator-lines to draw (keep small to avoid clutter)

%% 1) Load arc point sets
arcA = load_arc_points_auto(fileA);
arcB = load_arc_points_auto(fileB);

%% 2) Compute v_axis from clicked_points.mat (axis direction in the image)
v_axis = compute_v_axis_from_clicked(clicked_file);

%% 3) Resample arcs with a spline (uniform by arc length)
[xA, yA] = sample_spline_by_arclen(arcA, NsampA);
[xBd, yBd] = sample_spline_by_arclen(arcB, NsampB_dense);
XBd_h = [xBd(:) yBd(:) ones(numel(xBd),1)];

%% 4) For each sampled P on A, intersect the line (P x v_axis) with arc B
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

%% 5) Keep only good matches (remove failed / unstable intersections)
good = isfinite(resid) & resid <= max_abs_line_resid & all(isfinite(ptsB_match),2);
xA = xA(good); yA = yA(good);
ptsB_match = ptsB_match(good,:);
resid = resid(good);

%% 6) Harmonic midpoint (projective midpoint) on each generator line
PA = [xA(:) yA(:)];
PB = ptsB_match;
arc_perp_pts = harmonic_midpoint_on_line(PA, PB, v_axis);

% Compatibility alias used by the next script (conic fitting)
arc_pts = arc_perp_pts; 
save(fullfile(matDir, 'arc_perp.mat'), 'arc_perp_pts', 'arc_pts', 'resid');
fprintf('Saved %d perp-arc points to arc_perp.mat (mean match resid=%.3f px)\n', ...
    size(arc_perp_pts,1), mean(resid,'omitnan'));

%% 7) Visualization (optional): show a few (P,Q) matches and the midpoints M
if do_plot_steps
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

    % Overlay all midpoint points (the "perpendicular arc" samples)
    plot(arc_perp_pts(:,1), arc_perp_pts(:,2), 'y.', 'MarkerSize', 12);

    lgd = legend({'arc A','arc B','v_{axis}','generator lines (examples)','P on A','Q on B','M (harmonic midpoint)','to v_{axis}','arc perp (all M)'}, ...
        'Location','best');
    set(lgd, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k');
    hold off;
end


