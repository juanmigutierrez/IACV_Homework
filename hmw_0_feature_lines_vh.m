%% PART 2.1 — Feature extraction (straight line segments)
% Goal:
%   Detect useful straight line segments in the San Maurizio image using:
%   Canny edges + Hough transform. Save a visualization and the detected segments.
%
% Inputs:
%   - San Maurizio.jpg
%   - core_functions/* (helpers: to_gray, plot_lines, extend_segment)
%
% Outputs:
%   - images_feature_extraction/auto_lines_detected.png
%   - matfiles/feature_lines_vh.mat  (lines_all + params)

close all; clear; clc;

%% 0) Paths
baseDir = fileparts(mfilename('fullpath'));
addpath(fullfile(baseDir, 'core_functions'));

matDir = fullfile(baseDir, 'matfiles');
if exist(matDir, 'dir') ~= 7, mkdir(matDir); end

imgFeatDir = fullfile(baseDir, 'images_feature_extraction');
if exist(imgFeatDir, 'dir') ~= 7, mkdir(imgFeatDir); end

%% 1) Load image (RGB + grayscale)
img_file = 'San Maurizio.jpg';
I_rgb  = imread(img_file);
I_gray = to_gray(I_rgb);

%% 2) Parameters (simple set)
params = struct();

% Show figures while running (turn off if you just want to export the PNG)
params.show_figures = true;

% Optional: label each detected segment with an ID (for manual selection later)
params.label_lines     = true;
params.label_max       = 350;      % avoid clutter
params.label_offset_px = 6;
params.label_color     = [1 1 1];
params.label_bg        = [1 0 0];
params.label_font_size = 9;

% Canny edges
params.smooth_sigma = 1.3;   % Gaussian smoothing before edges
params.edge_sigma   = 15;    % bigger => fewer edges

% Hough line segments
params.hough_rho        = 1;
params.hough_theta      = -90:0.5:89.5;
params.hough_peaks      = 20;
params.hough_thresh     = 0.35;
params.hough_fill_gap   = 15;
params.hough_min_length = 120;

%% 3) Edge detection (Canny)
E = edge(imgaussfilt(I_gray, params.smooth_sigma), 'Canny', [], params.edge_sigma);

%% 4) Hough transform + segment extraction
[Hh, Th, Rh] = hough(E, 'RhoResolution', params.hough_rho, 'Theta', params.hough_theta);
P = houghpeaks(Hh, params.hough_peaks, 'Threshold', ceil(params.hough_thresh * max(Hh(:))));
lines_all = houghlines(E, Th, Rh, P, 'FillGap', params.hough_fill_gap, 'MinLength', params.hough_min_length);

fprintf('Detected %d Hough line segments.\n', numel(lines_all));

%% 5) Visualization overlay (and save)
plot_line_width = 3;
plot_extend_px  = 80; % extend segments in the plot (display only)

if params.show_figures
    fig = figure('Color','w', 'Visible', 'on');
else
    fig = figure('Color','w', 'Visible', 'off');
end

imshow(I_rgb); hold on;
plot_lines(lines_all, [0 1 1], plot_line_width, plot_extend_px); % cyan

% Label segments (helps when you want to manually pick specific ones)
if params.label_lines
    label_n = min(numel(lines_all), params.label_max);
    for i = 1:label_n
        p1 = double(lines_all(i).point1(:));
        p2 = double(lines_all(i).point2(:));
        [p1e, p2e] = extend_segment(p1, p2, plot_extend_px);

        pm = 0.5 * (p1e + p2e); % midpoint
        v = p2e - p1e;
        nv = norm(v);

        % Small normal offset so the text does not lie exactly on the line
        if nv > 1e-9
            n = [-v(2); v(1)] / nv;
        else
            n = [0; -1];
        end

        pt = pm + params.label_offset_px * n;
        text(pt(1), pt(2), sprintf('%d', i), ...
            'Color', params.label_color, ...
            'BackgroundColor', params.label_bg, ...
            'FontSize', params.label_font_size, ...
            'Margin', 1, ...
            'Clipping', 'on');
    end
end

title('Lines detected'); hold off;

exportgraphics(fig, fullfile(imgFeatDir, 'auto_lines_detected.png'), 'Resolution', 200);
if ~params.show_figures, close(fig); end

%% 6) Save results for later parts
save(fullfile(matDir, 'feature_lines_vh.mat'), 'lines_all', 'params');
