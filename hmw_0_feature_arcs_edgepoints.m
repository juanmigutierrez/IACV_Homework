%% PART 2.1 — Feature extraction (curved diagonal arcs)
% Goal:
%   Get edge points mainly on the curved diagonal ribs (ogival arcs).
%   To reduce clutter, we:
%   - work only on the upper vault (ROI)
%   - remove strong straight edges (Hough lines)
%   - keep only long + clearly curved connected components
%
% Inputs:
%   - San Maurizio.jpg
%   - core_functions/* (to_gray, extend_segment, segment_distance_mask, nonlinearity_score)
%
% Outputs:
%   - matfiles/arc_edgepoints_auto.mat   (arc_edgepoints Nx2 [x y] + params)
%   - images_feature_extraction/auto_arc_edges_only.png
%   - images_feature_extraction/auto_arc_edgepoints_overlay.png

close all; clear; clc;

%% 0) Paths (so the script runs from any folder)
baseDir = fileparts(mfilename('fullpath'));
addpath(fullfile(baseDir, 'core_functions'));

matDir = fullfile(baseDir, 'matfiles');
if exist(matDir, 'dir') ~= 7, mkdir(matDir); end

imgFeatDir = fullfile(baseDir, 'images_feature_extraction');
if exist(imgFeatDir, 'dir') ~= 7, mkdir(imgFeatDir); end

%% 1) Load image
img_file = 'San Maurizio.jpg';
I_rgb  = imread(img_file);
I_gray = to_gray(I_rgb);

%% 2) Parameters (simple tuning section)
params = struct();

% ROI (upper part of image)
params.auto_roi_top_fraction   = 0.66; % keep top ~66%
params.auto_roi_side_margin_px = 10;   % ignore a few pixels on the sides

% Edges (Canny)
params.smooth_sigma = 10;   % smoothing before edges (reduce texture)
params.edge_sigma   = 0.8;  % Canny sigma (bigger => fewer edges)

% Remove small noisy blobs
params.min_component_area   = 270;
params.min_component_length = 160;

% Hough lines (used only to suppress straight edges)
params.hough_rho        = 1;
params.hough_theta      = -90:0.5:89.5;
params.hough_peaks      = 40;
params.hough_thresh     = 0.25;
params.hough_fill_gap   = 20;
params.hough_min_length = 140;

% "Remove pixels near straight lines"
params.line_suppress_halfwidth_px = 3.0;
params.line_extend_px             = 220;

% Keep only clearly curved components
params.keep_max_components = 200;
params.min_nonlinearity   = 0.0003;

%% 3) ROI mask (upper vault)
[H, W] = size(I_gray);
roi_mask = true(H, W);
roi_mask(:, 1:params.auto_roi_side_margin_px) = false;
roi_mask(:, (W - params.auto_roi_side_margin_px + 1):W) = false;
roi_mask(round(H * params.auto_roi_top_fraction) + 1:end, :) = false;

%% 4) Edge detection (ROI only)
E = edge(imgaussfilt(I_gray, params.smooth_sigma), 'Canny', [], params.edge_sigma) & roi_mask;
E = bwmorph(E, 'thin', Inf);
E = bwareaopen(E, params.min_component_area);

%% 5) Remove straight edges (Hough)
[Hh, Th, Rh] = hough(E, 'RhoResolution', params.hough_rho, 'Theta', params.hough_theta);
P = houghpeaks(Hh, params.hough_peaks, 'Threshold', ceil(params.hough_thresh * max(Hh(:))));
lines_all = houghlines(E, Th, Rh, P, 'FillGap', params.hough_fill_gap, 'MinLength', params.hough_min_length);

line_mask = false(size(E));
for i = 1:numel(lines_all)
    p1 = double(lines_all(i).point1(:));
    p2 = double(lines_all(i).point2(:));
    [p1e, p2e] = extend_segment(p1, p2, params.line_extend_px);
    line_mask = line_mask | segment_distance_mask([H W], p1e, p2e, params.line_suppress_halfwidth_px);
end

E_curved = E & ~line_mask;
E_curved = bwareaopen(E_curved, params.min_component_area);
E_curved = bwmorph(E_curved, 'thin', Inf);

%% 6) Keep only long + curved components
% nonlinearity_score(): larger values = more curved (less like a straight line)
CC = bwconncomp(E_curved, 8);
stats = regionprops(CC, 'Area', 'PixelList');

keep  = false(numel(stats), 1);
score = zeros(numel(stats), 1);

for k = 1:numel(stats)
    n = stats(k).Area;
    if n < params.min_component_length
        continue;
    end
    pts = double(stats(k).PixelList); % Nx2 [x y]
    nl = nonlinearity_score(pts);
    if nl >= params.min_nonlinearity
        keep(k)  = true;
        score(k) = nl * n; % prefer components that are curved AND long
    end
end

idx_keep = find(keep);
if isempty(idx_keep)
    warning('No curved components kept. Try lowering edge_sigma/min_nonlinearity or disabling line suppression.');
end

% Keep only top-N components (avoid too many tiny pieces)
[~, ord] = sort(score(idx_keep), 'descend');
idx_keep = idx_keep(ord);
if numel(idx_keep) > params.keep_max_components
    idx_keep = idx_keep(1:params.keep_max_components);
end

% Build final binary mask
E_arcs = false(size(E_curved));
for ii = 1:numel(idx_keep)
    pix = stats(idx_keep(ii)).PixelList;          % Nx2 [x y]
    lin = sub2ind([H W], pix(:,2), pix(:,1));     % convert to linear indices
    E_arcs(lin) = true;
end

%% 7) Export edgepoints (Nx2 [x y])
[yy, xx] = find(E_arcs);
arc_edgepoints = [xx, yy];
save(fullfile(matDir, 'arc_edgepoints_auto.mat'), 'arc_edgepoints', 'params');

%% 8) Save images (binary + overlay)
imwrite(E_arcs, fullfile(imgFeatDir, 'auto_arc_edges_only.png'));

% Overlay in cyan (for the report)
overlay = repmat(I_gray, [1 1 3]); % robust even if input was grayscale
Ed = imdilate(E_arcs, strel('disk', 1));
overlay(:,:,1) = overlay(:,:,1) .* (~Ed) + 0.00 .* Ed;
overlay(:,:,2) = overlay(:,:,2) .* (~Ed) + 1.00 .* Ed;
overlay(:,:,3) = overlay(:,:,3) .* (~Ed) + 1.00 .* Ed;
imwrite(overlay, fullfile(imgFeatDir, 'auto_arc_edgepoints_overlay.png'));

%% 9) Quick plots (optional)
figure('Color','w'); imshow(I_rgb);   title('Original');
figure('Color','w'); imshow(E);       title('Edges (ROI)');
figure('Color','w'); imshow(overlay); title('Arc edgepoints (overlay)');

%% Summary
fprintf('Saved %d arc edgepoints to matfiles/arc_edgepoints_auto.mat\n', size(arc_edgepoints,1));
fprintf('Saved images to images_feature_extraction/\n');

