%% ============================================================
%  Extra — Plot arc_a / arc_a2 / arc_b points (multiple arcs)
%
%  Usage:
%    Run this script in the folder containing:
%      - San Maurizio.jpg (optional, for background)
%      - arc_a.mat, arc_a2.mat, arc_b.mat (any missing will be skipped)
%% ============================================================

close all; clear; clc;

img_file = 'San Maurizio.jpg';
arc_files = {'arc_a.mat','arc_a2.mat','arc_b.mat'};

if exist(img_file,'file')==2
    I = imread(img_file);
    figure; imshow(I); hold on; axis on;
else
    figure; hold on; axis equal; grid on;
    set(gca,'YDir','reverse'); % image-like coordinates
end

% Plot all available arcs
styles = {'o-','s-','^-','d-','>-','<-','p-','h-'};
cols = lines(max(numel(arc_files), 3));
legendEntries = {};
totalN = 0;

for k = 1:numel(arc_files)
    f = arc_files{k};
    if exist(f,'file')~=2
        warning('Missing %s (skipping)', f);
        continue;
    end
    pts = load_arc_points_auto(f);
    totalN = totalN + size(pts,1);
    st = styles{1 + mod(k-1, numel(styles))};
    plot(pts(:,1), pts(:,2), st, ...
        'Color', cols(k,:), 'LineWidth', 1.25, ...
        'MarkerSize', 5, 'MarkerFaceColor', cols(k,:));
    legendEntries{end+1} = sprintf('%s (N=%d)', f, size(pts,1)); %#ok<AGROW>
end

if isempty(legendEntries)
    error('None of the arc files were found: %s', strjoin(arc_files, ', '));
end

title(sprintf('Arc points (%d sets, total N=%d)', numel(legendEntries), totalN));
legend(legendEntries, 'Interpreter','none', 'Location','best');
hold off;

%% --- Local helper: load the "best" Nx2 numeric array from a .mat file ---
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

