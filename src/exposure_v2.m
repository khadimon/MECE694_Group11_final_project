%% exposure_v2.m
% MECE 694 Final Project - Ski-touring route optimization, Rogers Pass
% Step 5 (v2): Avalanche EXPOSURE model using a Mamdani Fuzzy Inference System.
%
% Replaces the hand-crafted trapezoid + D8 max rule (v0/v1) with a fuzzy
% system that combines three inputs into one exposure score:
%
%   Inputs:
%     1. slope     : local terrain slope (deg, 0-60)
%     2. forest    : Sentinel-2 NDVI forest mask (0=open, 1=treed)
%     3. overhead  : runout exposure from D8 flow-tracing (0-1, reused from v1)
%
%   Output:
%     exposure_fis : fuzzy exposure score (0-1)
%
% Requires: Fuzzy Logic Toolbox, Mapping Toolbox
%
% Inputs:  data/terrain.mat, features.mat, costs.mat, routes.mat
%          data/exposure_v1.mat  (reuses overhead layer from v1)
%          forest_data/forest_mask_30m.tif
% Output:  data/exposure_v2.mat

clear; clc; close all;
projectDir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projectDir, 'src'));
dataDir = fullfile(projectDir, 'data');
load(fullfile(dataDir, 'terrain.mat'),  'dtm', 'canopy');
load(fullfile(dataDir, 'features.mat'), 'slope', 'hillshade');
load(fullfile(dataDir, 'costs.mat'),    'timeH', 'noGo', 'p', 'dirs', 'edgeLen', 'R', 'cs');
load(fullfile(dataDir, 'routes.mat'),   'dest', 'startIdx');
load(fullfile(dataDir, 'exposure_v1.mat'), 'overhead', 'exposure');
exposure_v1 = exposure;   % keep v1 for comparison plot
[nR, nC, nD] = size(timeH);
N = nR * nC;

% ── Forest mask ───────────────────────────────────────────────────────────────
forestMaskFile = fullfile(projectDir, 'forest_data', 'forest_mask_30m.tif');
if ~isfile(forestMaskFile)
    % Accept the misspelled folder and filename used by the existing workspace data.
    forestMaskFile = fullfile(projectDir, 'forrest_data', 'forrest_mask_30m.tif');
end
if ~isfile(forestMaskFile)
    error('Forest mask not found. Expected forest_data/forest_mask_30m.tif.');
end
[forest_raw, ~] = readgeoraster(forestMaskFile);
forest_mask = double(forest_raw);
forest_mask(forest_mask < 0) = 0;
forest_mask = forest_mask(1:nR, 1:nC);
fprintf('Forest mask: %d x %d, mean cover = %.1f%%\n', ...
        size(forest_mask,1), size(forest_mask,2), 100*mean(forest_mask(:)));

%% 1. Build the Mamdani FIS
fis = mamfis('Name', 'AvalancheExposure');

% ── INPUT 1: Slope (degrees) ──────────────────────────────────────────────────
fis = addInput(fis, [0 60], 'Name', 'slope');
fis = addMF(fis, 'slope', 'trapmf', [0  0  15 25],  'Name', 'low');
fis = addMF(fis, 'slope', 'trimf',  [20 27 35],      'Name', 'moderate');
fis = addMF(fis, 'slope', 'trimf',  [30 38 46],      'Name', 'steep');
fis = addMF(fis, 'slope', 'trapmf', [42 50 60 60],   'Name', 'very_steep');

% ── INPUT 2: Forest cover (0-1) ───────────────────────────────────────────────
fis = addInput(fis, [0 1], 'Name', 'forest');
fis = addMF(fis, 'forest', 'trapmf', [0    0    0.15 0.35], 'Name', 'open');
fis = addMF(fis, 'forest', 'trimf',  [0.25 0.50 0.75],      'Name', 'scattered');
fis = addMF(fis, 'forest', 'trapmf', [0.65 0.80 1.0  1.0],  'Name', 'dense');

% ── INPUT 3: Overhead exposure (0-1) ─────────────────────────────────────────
fis = addInput(fis, [0 1], 'Name', 'overhead');
fis = addMF(fis, 'overhead', 'trapmf', [0    0    0.2  0.4],  'Name', 'low');
fis = addMF(fis, 'overhead', 'trimf',  [0.3  0.5  0.7],       'Name', 'medium');
fis = addMF(fis, 'overhead', 'trapmf', [0.6  0.8  1.0  1.0],  'Name', 'high');

% ── OUTPUT: Exposure (0-1) ────────────────────────────────────────────────────
fis = addOutput(fis, [0 1], 'Name', 'exposure');
fis = addMF(fis, 'exposure', 'trapmf', [0    0    0.05 0.15], 'Name', 'negligible');
fis = addMF(fis, 'exposure', 'trimf',  [0.10 0.25 0.40],      'Name', 'low');
fis = addMF(fis, 'exposure', 'trimf',  [0.30 0.50 0.70],      'Name', 'moderate');
fis = addMF(fis, 'exposure', 'trimf',  [0.60 0.75 0.90],      'Name', 'high');
fis = addMF(fis, 'exposure', 'trapmf', [0.85 0.95 1.0  1.0],  'Name', 'extreme');

%% 2. Fuzzy rules
% [slope  forest  overhead  output  weight  AND=1/OR=2]
% Slope:    1=low  2=moderate  3=steep  4=very_steep   0=any
% Forest:   1=open  2=scattered  3=dense               0=any
% Overhead: 1=low  2=medium  3=high                    0=any
% Exposure: 1=negligible  2=low  3=moderate  4=high  5=extreme
ruleList = [
% --- Flat/gentle terrain ---
1  1  1   1  1  1;
1  2  1   1  1  1;
1  3  1   1  1  1;
1  1  2   2  1  1;
1  1  3   3  1  1;
1  3  3   2  1  1;
% --- Moderate slope ---
2  1  1   3  1  1;
2  2  1   2  1  1;
2  3  1   1  1  1;
2  1  2   4  1  1;
2  2  2   3  1  1;
2  3  2   2  1  1;
2  1  3   4  1  1;
2  2  3   3  1  1;
2  3  3   2  1  1;
% --- Steep slope ---
3  1  1   4  1  1;
3  2  1   3  1  1;
3  3  1   2  1  1;
3  1  2   5  1  1;
3  2  2   4  1  1;
3  3  2   3  1  1;
3  1  3   5  1  1;
3  2  3   5  1  1;
3  3  3   4  1  1;
% --- Very steep: rock face, lower release but high runout risk ---
4  1  1   2  1  1;
4  2  1   2  1  1;
4  3  1   1  1  1;
4  1  2   4  1  1;
4  2  2   3  1  1;
4  3  2   2  1  1;
4  1  3   5  1  1;
4  2  3   4  1  1;
4  3  3   3  1  1;
% --- Catch-all rules to prevent no-fire warnings ---
0  1  3   4  0.5  1;   % any slope, open forest, high overhead -> high (weak)
0  1  0   2  0.3  1;   % any slope, open forest, any overhead  -> low (weak)
];

fis = addRule(fis, ruleList);
fprintf('FIS built: %d inputs, %d rules\n', numel(fis.Inputs), numel(fis.Rules));

%% 3. Plot membership functions
figure('Name', 'FIS membership functions', 'Position', [50 50 1200 800]);
tiledlayout(2, 2, 'TileSpacing', 'compact');
inputNames = {'slope', 'forest', 'overhead'};
for i = 1:3
    nexttile;
    plotmf(fis, 'input', i);
    title(['Input ' num2str(i) ': ' inputNames{i}]);
    grid on;
end
nexttile;
plotmf(fis, 'output', 1);
title('Output: exposure');
grid on;

%% 4. Evaluate FIS on every grid cell
slope_clipped = min(slope(:), 60);
inputs = [slope_clipped, forest_mask(:), overhead(:)];
fprintf('Evaluating FIS on %d cells...\n', N);
tic;
% A few cells (low slope + dense forest + medium overhead, ~0.35% of the grid)
% match no rule, so MATLAB gives them the default output 0.5. It would print one
% warning per such cell, so that message is switched off; results are unchanged.
evalOpt = evalfisOptions('NoRuleFiredMessage', 'none');
exposure_fis_col = evalfis(fis, inputs, evalOpt);
fprintf('Done in %.1f s\n', toc);
exposure_fis = reshape(max(0, min(1, exposure_fis_col)), nR, nC);

%% 5. Stats comparison
fprintf('\n--- Exposure comparison ---\n');
S0 = load(fullfile(dataDir, 'exposure_v0.mat'), 'exposure');
fprintf('v0:  exposure>0.5 = %.1f%%  (terrain only)\n', 100*mean(S0.exposure(:) > 0.5));
fprintf('v1:  exposure>0.5 = %.1f%%  (+ Sentinel forest)\n', 100*mean(exposure_v1(:) > 0.5));
fprintf('v2:  exposure>0.5 = %.1f%%  (Mamdani fuzzy)\n', ...
        100*mean(exposure_fis(:) > 0.5));

%% 6. Per-move exposure cost
wList = [0 0.25 0.5 1 2 4 8 16 32 64];
timeMin = 60 * timeH;
expoMin = NaN(nR, nC, nD);
for k = 1:nD
    dr = dirs(k,1);  dc = dirs(k,2);
    Et = NaN(nR, nC);
    rows = max(1, 1-dr) : min(nR, nR-dr);
    cols = max(1, 1-dc) : min(nC, nC-dc);
    Et(rows, cols) = exposure_fis(rows+dr, cols+dc);
    ek = 0.5 * (exposure_fis + Et) .* timeMin(:,:,k);
    ek(isinf(timeMin(:,:,k))) = Inf;
    expoMin(:,:,k) = ek;
end

%% 7. Weighted-sum A* sweep
[Cc, Rr] = meshgrid(1:nC, 1:nR);
nW = numel(wList);
front = struct();
fprintf('\n%-14s %6s %9s %11s %12s %13s\n', 'Destination', 'w', 'Time', 'Exposure', ...
        'Time +%%', 'Exposure -%%');
fprintf('%s\n', repmat('-', 1, 70));
for j = 1:numel(dest)
    goal = dest(j).idx;
    [rg, cg] = ind2sub([nR nC], goal);
    d    = cs * hypot(Rr - rg, Cc - cg);
    dzUp = max(dtm(goal) - dtm, 0);
    hT   = 60 * (d/1000/p.kmPerUnit + dzUp/p.vertPerUnit) / p.unitsPerHour;
    T = NaN(nW,1); X = NaN(nW,1); paths = cell(nW,1);
    for iw = 1:nW
        cube = timeMin + wList(iw) * expoMin;
        path = astarGrid(cube, startIdx, goal, hT(:), dirs);
        paths{iw} = path;
        T(iw) = pathCost(path, timeMin, dirs, nR, nC);
        X(iw) = pathCost(path, expoMin, dirs, nR, nC);
        fprintf('%-14s %6.2f %7.0f m %9.1f m %11.1f%% %12.1f%%\n', dest(j).name, ...
                wList(iw), T(iw), X(iw), 100*(T(iw)/T(1)-1), 100*(1-X(iw)/X(1)));
    end
    nUnique = size(unique(round([T X],6),'rows'),1);
    fprintf('%-14s -> %d distinct routes from %d weights\n\n','',nUnique,nW);
    front(j).T = T; front(j).X = X; front(j).paths = paths;
end

%% 8. Save (BEFORE figures that might reference it)
save(fullfile(dataDir, 'exposure_v2.mat'), 'exposure_fis', 'expoMin', ...
     'timeMin', 'front', 'wList', 'fis');
fprintf('Saved exposure_v2.mat\n');

%% 9. Figures
xC = R.XWorldLimits + [0.5 -0.5]*cs;
yC = fliplr(R.YWorldLimits + [0.5 -0.5]*cs);
cmapW = parula(nW);

% (a) FIS membership functions already plotted above

% (b) v1 vs v2 exposure maps side by side
figure('Name', 'Exposure v1 vs v2', 'Position', [60 60 1300 520]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile;
imagesc(xC, yC, hillshade); colormap(gca, gray); clim([0 1]);
set(gca, 'YDir', 'normal'); axis image; hold on;
rgb = cat(3, ones(nR,nC), 0.4*(1-exposure_v1), zeros(nR,nC));
image(xC, yC, rgb, 'AlphaData', 0.75*exposure_v1);
hold off; title('v1 (trapezoid + forest)'); xlabel('Easting (m)');
nexttile;
imagesc(xC, yC, hillshade); colormap(gca, gray); clim([0 1]);
set(gca, 'YDir', 'normal'); axis image; hold on;
rgb = cat(3, ones(nR,nC), 0.4*(1-exposure_fis), zeros(nR,nC));
image(xC, yC, rgb, 'AlphaData', 0.75*exposure_fis);
hold off; title('v2 (Mamdani fuzzy)'); xlabel('Easting (m)');

% (c) Routes coloured by w
figure('Name', 'Weighted-sum routes v2', 'Position', [40 40 1500 850]);
tiledlayout(2, 3, 'TileSpacing', 'compact');
for j = 1:numel(dest)
    nexttile;
    imagesc(xC, yC, hillshade); colormap(gca, gray); clim([0 1]);
    set(gca, 'YDir', 'normal'); axis image; hold on;
    rgb = cat(3, ones(nR,nC), 0.4*(1-exposure_fis), zeros(nR,nC));
    image(xC, yC, rgb, 'AlphaData', 0.45*exposure_fis);
    allX = []; allY = [];
    for iw = 1:nW
        [x, y] = cellXY(front(j).paths{iw}, nR, R, cs);
        plot(x, y, '-', 'Color', cmapW(iw,:), 'LineWidth', 1.8);
        allX = [allX; x]; allY = [allY; y]; %#ok<AGROW>
    end
    [sx, sy] = cellXY(startIdx, nR, R, cs);
    [gx, gy] = cellXY(dest(j).idx, nR, R, cs);
    plot(sx, sy, 's', 'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'k', 'MarkerSize', 9);
    plot(gx, gy, '^', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'MarkerSize', 9);
    hold off; pad = 400;
    xlim([min(allX)-pad max(allX)+pad]); ylim([min(allY)-pad max(allY)+pad]);
    title(dest(j).name);
end
nexttile; axis off;
colormap(gca, cmapW); clim([0.5 nW+0.5]);
cb = colorbar('Location', 'west'); cb.Ticks = 1:nW;
cb.TickLabels = arrayfun(@(w) sprintf('w=%g',w), wList, 'UniformOutput', false);
title('Route colour = w');

% (d) Pareto trade-off plots v2
figure('Name', 'Time vs exposure trade-off v2', 'Position', [100 100 1100 650]);
tiledlayout(2, 3, 'TileSpacing', 'compact');
for j = 1:numel(dest)
    nexttile;
    plot(front(j).T, front(j).X, '-', 'Color', [0.6 0.6 0.6]); hold on;
    scatter(front(j).T, front(j).X, 50, 1:nW, 'filled', 'MarkerEdgeColor', 'k');
    colormap(gca, cmapW); hold off; grid on;
    xlabel('Time (min)'); ylabel('Exposure (exposed min)');
    title(dest(j).name);
end

% (e) v1 vs v2 Pareto comparison per destination
load(fullfile(dataDir, 'exposure_v1.mat'), 'front', 'wList');
front_v1 = front;
figure('Name', 'Pareto v1 vs v2', 'Position', [100 100 1300 750]);
tiledlayout(2, 3, 'TileSpacing', 'compact');
for j = 1:numel(dest)
    nexttile;
    plot(front_v1(j).T, front_v1(j).X, 'b-o', 'LineWidth', 1.5, ...
         'MarkerFaceColor', 'b', 'DisplayName', 'v1 trapezoid'); hold on;
    load(fullfile(dataDir, 'exposure_v2.mat'), 'front');
    plot(front(j).T, front(j).X, 'r-o', 'LineWidth', 1.5, ...
         'MarkerFaceColor', 'r', 'DisplayName', 'v2 fuzzy');
    hold off; grid on; legend('Location', 'northeast');
    xlabel('Time (min)'); ylabel('Exposure (exposed min)');
    title(dest(j).name);
end

%% 10. Save figures
saveFigures('exposure_v2');
fprintf('All done.\n');

%% ======================= Local functions =======================
function c = pathCost(path, cube, dirs, nR, nC)
    [r, cl] = ind2sub([nR nC], path);
    kTab = zeros(3);
    for k = 1:size(dirs,1), kTab(dirs(k,1)+2, dirs(k,2)+2) = k; end
    kk  = kTab(sub2ind([3 3], diff(r)+2, diff(cl)+2));
    idx = sub2ind([nR nC size(cube,3)], r(1:end-1), cl(1:end-1), kk);
    c = sum(cube(idx));
end

function [x, y] = cellXY(idx, nR, R, cs)
    [r, c] = ind2sub([nR 1e6], idx);
    x = R.XWorldLimits(1) + (c - 0.5) * cs;
    y = R.YWorldLimits(2) - (r - 0.5) * cs;
end
