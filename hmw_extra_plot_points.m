%% Plot arc point sets (arc_a / arc_a2 / arc_b).

close all; clear; clc;

addpath(fullfile(fileparts(mfilename('fullpath')), 'core_functions'));
baseDir = fileparts(mfilename('fullpath'));
matDir = fullfile(baseDir, 'matfiles');

img_file = 'San Maurizio.jpg';
arc_files = {fullfile(matDir,'arc_a.mat'), fullfile(matDir,'arc_a2.mat'), fullfile(matDir,'arc_b.mat')};
I = imread(img_file);
figure; imshow(I); hold on; axis on;

% Plot all available arcs
styles = {'o-','s-','^-','d-','>-','<-','p-','h-'};
cols = lines(max(numel(arc_files), 3));
legendEntries = {};
totalN = 0;

for k = 1:numel(arc_files)
    f = arc_files{k};
    if exist(f, 'file') ~= 2
        continue;
    end
    pts = load_arc_points_auto(f);
    totalN = totalN + size(pts,1);
    st = styles{1 + mod(k-1, numel(styles))};
    plot(pts(:,1), pts(:,2), st, ...
        'Color', cols(k,:), 'LineWidth', 1.25, ...
        'MarkerSize', 5, 'MarkerFaceColor', cols(k,:));
    [~, nm, ext] = fileparts(f);
    legendEntries{end+1} = sprintf('%s%s (N=%d)', nm, ext, size(pts,1));
end

if isempty(legendEntries)
    error('None of the arc files were found: %s', strjoin(arc_files, ', '));
end

title(sprintf('Arc points (%d sets, total N=%d)', numel(legendEntries), totalN));
legend(legendEntries, 'Interpreter','none', 'Location','best');
hold off;

