%% search_comparison.m
% MECE 694 Final Project - Ski-touring route optimization, Rogers Pass
% Step 4b: Compare single-objective SEARCH strategies on the same routing problem.
%
% Methods (course week 4: uninformed vs informed search)
%   Uninformed - no knowledge of where the goal is
%     BFS               fewest moves; ignores how much each move costs
%     Dijkstra          uniform-cost search; optimal, explores in every direction
%   Informed - use h = a lower bound on the remaining cost to the goal
%     A*                f = g + h         optimal, expands far fewer cells
%     Weighted A*       f = g + eps*h     cost <= eps x optimal, fewer cells again
%     Greedy best-first f = h             heads straight for the goal, no guarantee
%
% Every method is run for both objectives (time and effort) and all five
% destinations. Metrics: cost above the optimum (gap), cells expanded, runtime.
% Last, the fastest and least-effort routes are compared for each method, to
% show that the time/effort collapse comes from the cost models, not from A*.
%
% Inputs:  data/terrain.mat, features.mat, costs.mat, routes.mat
% Output:  data/search_comparison.mat, figures/Search_footprint.png,
%          figures/Search_tradeoff.png

clear; clc; close all;
root    = fileparts(fileparts(mfilename('fullpath')));   % project root (works with run() or F5)
dataDir = fullfile(root, 'data');
figDir  = fullfile(root, 'figures');
addpath(fullfile(root, 'src'));

load(fullfile(dataDir, 'terrain.mat'),  'dtm');
load(fullfile(dataDir, 'features.mat'), 'hillshade');
load(fullfile(dataDir, 'costs.mat'),    'timeH', 'effortJ', 'p', 'dirs', 'edgeLen', 'R', 'cs');
load(fullfile(dataDir, 'routes.mat'),   'dest', 'startIdx');
[nR, nC, nD] = size(timeH);
nDest = numel(dest);

nRep     = 3;     % repeat each search and keep the median runtime
showDest = 2;     % destination drawn in the search-footprint figure (2 = Video Peak)

%% 1. Methods: priority key f = wG*g + wH*h  (see astarGrid.m)
meth = struct( ...
    'name',  {'BFS', 'Dijkstra', 'A*', 'Weighted A* (\epsilon = 1.5)', ...
              'Weighted A* (\epsilon = 3)', 'Greedy best-first'}, ...
    'short', {'BFS', 'Dijkstra', 'A*', 'WA* 1.5', 'WA* 3', 'Greedy'}, ...
    'wG',    {1, 1, 1, 1,   1, 0}, ...
    'wH',    {0, 0, 1, 1.5, 3, 1}, ...
    'unit',  {true, false, false, false, false, false});   % BFS = every move costs 1
nM = numel(meth);  iDijk = 2;  iAstar = 3;

objNames  = {'time', 'effort'};
objUnits  = {'min', 'kcal'};
costCubes = {timeH, effortJ};
unitCube  = ones(nR, nC, nD);
unitCube(~isfinite(timeH)) = Inf;          % same blocked moves as the real graph

%% 2. Heuristic constants (same admissible heuristics as astar_routes.m)
iAll   = linspace(-0.45, 0.45, 4001);
CwMin  = min(minettiCw(iAll));                                   % J/kg/m
iUp    = linspace(1e-3, tand(p.maxSkinAngle), 4000);
eUpMin = min(minettiCw(iUp) .* sqrt(1 + iUp.^2) ./ iUp);        % J/kg per m climbed
[Cc, Rr] = meshgrid(1:nC, 1:nR);

%% 3. Run every method x destination x objective
cost   = NaN(nM, nDest, 2);    % route cost in the objective's units (min or kcal)
nExp   = NaN(nM, nDest, 2);    % cells expanded
tRun   = NaN(nM, nDest, 2);    % median runtime (s)
timeOf = NaN(nM, nDest, 2);    % every route's time (min) ...
effOf  = NaN(nM, nDest, 2);    % ... and effort (kcal), whichever objective found it
lenKm  = NaN(nM, nDest, 2);
paths  = cell(nM, nDest, 2);
footprint = cell(nM, 1);       % expanded cells, for the figure

fprintf('Running %d methods x %d destinations x 2 objectives (%d repeats each)...\n', ...
        nM, nDest, nRep);
for j = 1:nDest
    goal = dest(j).idx;
    [rg, cg] = ind2sub([nR nC], goal);
    d    = cs * hypot(Rr - rg, Cc - cg);             % straight-line distance (m)
    dzUp = max(dtm(goal) - dtm, 0);                  % net climb still needed (m)
    hAll = {(d/1000/p.kmPerUnit + dzUp/p.vertPerUnit) / p.unitsPerHour, ...   % hours
            max(CwMin * d, eUpMin * dzUp)};                                    % J/kg

    for o = 1:2
        for m = 1:nM
            if meth(m).unit, cube = unitCube; else, cube = costCubes{o}; end
            tr = zeros(nRep, 1);
            for r = 1:nRep
                tic;
                [path, ~, ne, cl] = astarGrid(cube, startIdx, goal, hAll{o}(:), dirs, ...
                                              meth(m).wH, meth(m).wG);
                tr(r) = toc;
            end
            if isempty(path)
                warning('%s found no route to %s.', meth(m).short, dest(j).name);
                continue
            end
            s = evalRoute(path, timeH, effortJ, dirs, edgeLen, p);
            timeOf(m,j,o) = s.timeMin;
            effOf(m,j,o)  = s.effortKcal;
            lenKm(m,j,o)  = s.lengthKm;
            cost(m,j,o)   = s.timeMin * (o == 1) + s.effortKcal * (o == 2);
            nExp(m,j,o)   = ne;
            tRun(m,j,o)   = median(tr);
            paths{m,j,o}  = path;
            if j == showDest && o == 1, footprint{m} = cl; end
        end
    end
end
gap = 100 * (cost ./ cost(iAstar,:,:) - 1);          % % above the optimal (A*) cost

% Sanity checks: Dijkstra and A* are both optimal; weighted A* must respect its bound
assert(all(abs(gap(iDijk,:,:)) < 1e-6, 'all'), 'Dijkstra and A* disagree - check heuristics!');
for m = find([meth.wH] > 1 & [meth.wG] == 1)
    fprintf('%-8s worst gap %.2f%%  (guaranteed <= %.0f%%)\n', meth(m).short, ...
            max(gap(m,:,:), [], 'all'), 100*(meth(m).wH - 1));
end

%% 4. Tables
for o = 1:2
    fprintf('\n=== Objective: minimise %s ===\n', objNames{o});
    fprintf('%-14s %-9s %10s %8s %10s %8s %10s\n', 'Destination', 'Method', ...
            ['Cost (' objUnits{o} ')'], 'Gap', 'Expanded', '% Dijk', 'Runtime');
    fprintf('%s\n', repmat('-', 1, 75));
    for j = 1:nDest
        for m = 1:nM
            fprintf('%-14s %-9s %10.0f %7.1f%% %10d %7.1f%% %8.1f ms\n', dest(j).name, ...
                    meth(m).short, cost(m,j,o), gap(m,j,o), nExp(m,j,o), ...
                    100*nExp(m,j,o)/nExp(iDijk,j,o), 1000*tRun(m,j,o));
        end
        fprintf('\n');
    end
end

fprintf('=== Summary: %d destinations x 2 objectives ===\n', nDest);
fprintf('%-9s %10s %10s %18s %14s\n', 'Method', 'Mean gap', 'Worst gap', ...
        'Expanded (% Dijk)', 'Median time');
fprintf('%s\n', repmat('-', 1, 65));
for m = 1:nM
    g = gap(m,:,:);  e = 100 * nExp(m,:,:) ./ nExp(iDijk,:,:);  t = 1000 * tRun(m,:,:);
    fprintf('%-9s %9.2f%% %9.2f%% %17.1f%% %11.1f ms\n', meth(m).short, ...
            mean(g(:)), max(g(:)), mean(e(:)), median(t(:)));
end

% Does effort still collapse into time under every search method?
% (BFS is skipped: it ignores costs, so its "fastest" and "least-effort" routes are identical.)
fprintf('\n=== Fastest vs least-effort route, per search method (mean over destinations) ===\n');
fprintf('%-9s %16s %14s %16s %14s\n', 'Method', 'Extra time', 'Effort saved', ...
        'Mean separation', 'Within 60 m');
fprintf('%s\n', repmat('-', 1, 75));
sep = NaN(nM, nDest);  close60 = NaN(nM, nDest);
for m = 2:nM
    for j = 1:nDest
        [sep(m,j), close60(m,j)] = routeSeparation(paths{m,j,1}, paths{m,j,2}, nR, cs);
    end
    xt = 100 * (timeOf(m,:,2) ./ timeOf(m,:,1) - 1);   % least-effort route: extra time
    xe = 100 * (1 - effOf(m,:,2) ./ effOf(m,:,1));     % least-effort route: effort saved
    fprintf('%-9s %15.1f%% %13.1f%% %14.0f m %13.0f%%\n', meth(m).short, ...
            mean(xt), mean(xe), mean(sep(m,:)), mean(close60(m,:)));
end
fprintf('(Dijkstra and A* agree: the collapse is a property of the cost models, not of A*.\n');
fprintf(' The approximate methods'' routes are too far from optimal for this comparison to mean much.)\n');

%% 5. Figure: search footprint for one destination (time objective)
xC = R.XWorldLimits + [0.5 -0.5]*cs;
yC = fliplr(R.YWorldLimits + [0.5 -0.5]*cs);
[sx, sy] = cellXY(startIdx, nR, R, cs);
[gx, gy] = cellXY(dest(showDest).idx, nR, R, cs);
blue = cat(3, 0.15*ones(nR,nC), 0.45*ones(nR,nC), ones(nR,nC));

figure('Name', 'Search footprint', 'Position', [40 40 1500 900]);
tl = tiledlayout(2, 3, 'TileSpacing', 'compact');
title(tl, sprintf('Cells expanded on the way to %s (minimise time)', dest(showDest).name));
for m = 1:nM
    nexttile;
    imagesc(xC, yC, hillshade); colormap(gca, gray); clim([0 1]);
    set(gca, 'YDir', 'normal'); axis image; hold on;
    image(xC, yC, blue, 'AlphaData', 0.45 * reshape(double(footprint{m}), nR, nC));
    [x, y] = cellXY(paths{m,showDest,1}, nR, R, cs);
    plot(x, y, 'r-', 'LineWidth', 2);
    plot(sx, sy, 's', 'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'k', 'MarkerSize', 9);
    plot(gx, gy, '^', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'MarkerSize', 9);
    hold off;
    title({meth(m).name, sprintf('%s cells expanded,  time %+.1f%%', ...
           fmtInt(nExp(m,showDest,1)), gap(m,showDest,1))});
    set(gca, 'XTick', [], 'YTick', []);
end

%% 6. Figure: search effort vs solution quality, and runtime
cols = lines(nM);
mk   = {'o', 's', '^', 'd', 'v', 'p'};
figure('Name', 'Search trade-off', 'Position', [80 80 1300 520]);
tiledlayout(1, 2, 'TileSpacing', 'compact');

nexttile; hold on;
hLeg = gobjects(nM, 1);
for m = 1:nM
    for o = 1:2
        fc = cols(m,:);  if o == 2, fc = 'none'; end
        hl = plot(squeeze(nExp(m,:,o)), squeeze(gap(m,:,o)), mk{m}, 'LineStyle', 'none', ...
                  'MarkerEdgeColor', cols(m,:), 'MarkerFaceColor', fc, 'MarkerSize', 9, ...
                  'LineWidth', 1.2);
        if o == 1, hLeg(m) = hl; end
    end
end
hold off; grid on; set(gca, 'XScale', 'log');
xlabel('Cells expanded (log scale)'); ylabel('Cost above the optimum (%)');
legend(hLeg, {meth.short}, 'Location', 'northeast');
title({'Search effort vs route quality', 'filled = minimise time, open = minimise effort'});

nexttile;
medT = arrayfun(@(m) 1000 * median(reshape(tRun(m,:,:), [], 1)), 1:nM);
b = bar(medT);  b.FaceColor = 'flat';  b.CData = cols;
set(gca, 'YScale', 'log', 'XTickLabel', {meth.short}); grid on;
ylabel('Median runtime per search (ms, log scale)');
title('Runtime');

%% 7. Save
save(fullfile(dataDir, 'search_comparison.mat'), 'meth', 'objNames', 'cost', 'gap', ...
     'nExp', 'tRun', 'timeOf', 'effOf', 'lenKm', 'paths', 'sep', 'close60');
if ~exist(figDir, 'dir'), mkdir(figDir); end
exportgraphics(findobj('Type', 'figure', 'Name', 'Search footprint'), ...
               fullfile(figDir, 'Search_footprint.png'), 'Resolution', 300);
exportgraphics(findobj('Type', 'figure', 'Name', 'Search trade-off'), ...
               fullfile(figDir, 'Search_tradeoff.png'), 'Resolution', 300);
fprintf('\nSaved search_comparison.mat and figures/Search_*.png\n');

%% ======================= Local functions =======================
function s = evalRoute(path, timeH, effortJ, dirs, edgeLen, p)
% Time (min), effort (kcal) and length (km) of a route, whatever found it.
    [nR, nC, nD] = size(timeH);
    [r, c] = ind2sub([nR nC], path);
    kTab = zeros(3);                           % (d_row, d_col) -> direction index
    for k = 1:nD, kTab(dirs(k,1)+2, dirs(k,2)+2) = k; end
    kk  = kTab(sub2ind([3 3], diff(r)+2, diff(c)+2));
    idx = sub2ind([nR nC nD], r(1:end-1), c(1:end-1), kk);
    s.timeMin    = 60 * sum(timeH(idx));
    s.effortKcal = sum(effortJ(idx)) * p.mass / 4184;
    s.lengthKm   = sum(edgeLen(kk)) / 1000;
end

function [meanSep, pctClose] = routeSeparation(pathA, pathB, nR, cs)
% Mean nearest-cell distance between two routes (both directions), and the
% % of route B within 60 m (2 cells) of route A. Same as astar_routes.m.
    [rA, cA] = ind2sub([nR 1e6], pathA);
    [rB, cB] = ind2sub([nR 1e6], pathB);
    D = cs * hypot(rA - rB', cA - cB');
    dAB = min(D, [], 2);  dBA = min(D, [], 1)';
    meanSep  = mean([dAB; dBA]);
    pctClose = 100 * mean(dBA <= 60);
end

function [x, y] = cellXY(idx, nR, R, cs)
% Grid cell -> UTM coordinates of the cell centre (row 1 = north)
    [r, c] = ind2sub([nR 1e6], idx);
    x = R.XWorldLimits(1) + (c - 0.5) * cs;
    y = R.YWorldLimits(2) - (r - 0.5) * cs;
end

function C = minettiCw(i)
% Minetti et al. (2002) energy cost of walking, J/kg/m (same as time_effort_models.m)
    C = 280.5*i.^5 - 58.7*i.^4 - 76.8*i.^3 + 51.9*i.^2 + 19.6*i + 2.5;
end

function s = fmtInt(n)
% 123456 -> '123,456'
    s = regexprep(sprintf('%d', round(n)), '(\d)(?=(\d{3})+$)', '$1,');
end
