%% title_figure.m
% MECE 694 Final Project - Ski-touring route optimization, Rogers Pass
% Title-slide background: one optimized route drawn on shaded terrain,
% coloured by elevation (parula, blue = valley, yellow = peaks).
% No axes, labels or colorbar: just the picture, cropped to 16:9.
% Also makes a 3D version (terrain block with the route draped on it).
%
% Inputs:  data/terrain.mat, data/features.mat, data/costs.mat,
%          data/routes.mat, data/exposure_v1.mat (falls back to exposure_v0.mat)
% Run from the repo root after addpath('src').
% Output:  figures/title_background.png, figures/title_background_3d.png

clear; clc; close all;
dataDir = 'data';
load(fullfile(dataDir, 'terrain.mat'),     'dtm');
load(fullfile(dataDir, 'features.mat'),    'hillshade');
load(fullfile(dataDir, 'costs.mat'),       'R', 'cs');
load(fullfile(dataDir, 'routes.mat'),      'dest', 'startIdx');
% Use the forest-aware routes (v1) if they exist, otherwise the terrain-only ones (v0)
if isfile(fullfile(dataDir, 'exposure_v1.mat'))
    routeFile = 'exposure_v1.mat';
else
    routeFile = 'exposure_v0.mat';
    warning('exposure_v1.mat not found - using v0 routes instead.');
end
load(fullfile(dataDir, routeFile), 'front', 'wList');
[nR, nC] = size(dtm);

%% 1. Settings - change these to taste
destName     = 'Video Peak';   % which route to draw
wPick        = 2;              % which exposure weight (must be in wList)
routeSide    = 'right';        % 'right', 'left' or 'centre': leaves room for the title
zoomOut      = 1.7;            % crop size relative to the route's extent
contourStep  = 40;             % thin contour interval (m)
indexStep    = 200;            % bold contour interval (m)
smoothRoute  = true;           % soften the 8-direction staircase (display only)
outFile      = fullfile('figures', 'title_background.png');

% 3D version
outFile3D    = fullfile('figures', 'title_background_3d.png');
vertExag     = 1.5;            % vertical exaggeration (1 = true scale)
view3D       = [-25 32];       % [azimuth elevation] in degrees: camera direction
zoom3D       = 1.35;           % >1 zooms in, <1 zooms out
bg3D         = [0.07 0.11 0.16];  % background colour around the 3D block
crop3D       = 1.25;           % 3D crop size relative to the 2D crop (more context)

%% 2. Pick the route
j  = find(strcmp({dest.name}, destName), 1);
iw = find(abs(wList - wPick) < 1e-9, 1);
assert(~isempty(j) && ~isempty(iw), 'Destination or w not found.');
path = front(j).paths{iw};

% Cell centres in UTM (row 1 = north)
x = R.XWorldLimits(1) + ((1:nC) - 0.5) * cs;
y = R.YWorldLimits(2) - ((1:nR) - 0.5) * cs;
[pr, pc] = ind2sub([nR nC], path);
xr = x(pc)';  yr = y(pr)';
if smoothRoute
    xr = smoothdata(xr, 'movmean', 5);  yr = smoothdata(yr, 'movmean', 5);
    xr([1 end]) = x(pc([1 end]));  yr([1 end]) = y(pr([1 end]));   % keep true endpoints
end

%% 3. 16:9 crop around the route
spanX = (max(xr) - min(xr)) * zoomOut;
spanY = (max(yr) - min(yr)) * zoomOut;
W = max(spanX, spanY * 16/9);   H = W * 9/16;
yc = mean([min(yr) max(yr)]);
switch routeSide
    case 'right',  xl = [max(xr) + 0.10*W - W, max(xr) + 0.10*W];
    case 'left',   xl = [min(xr) - 0.10*W, min(xr) - 0.10*W + W];
    otherwise,     xl = mean([min(xr) max(xr)]) + [-W W]/2;
end
yl = yc + [-H H]/2;
% keep the crop inside the grid
xl = xl - min(0, xl(1) - x(1)) - max(0, xl(2) - x(end));
yl = yl - min(0, yl(1) - y(end)) - max(0, yl(2) - y(1));

%% 4. Elevation colours x hillshade = shaded relief
inCrop = (x >= xl(1) & x <= xl(2));  inCropY = (y >= yl(1) & y <= yl(2));
zc = dtm(inCropY, inCrop);
zl = [min(zc(:)) max(zc(:))];                    % stretch colours over the visible area
E  = (dtm - zl(1)) / diff(zl);
E  = min(max(E, 0), 1);  E(isnan(E)) = 0;
cmap = parula(256);
rgb  = reshape(cmap(round(E*255) + 1, :), nR, nC, 3);
shade = 0.45 + 0.55 * hillshade;                 % keep shadows from going black
rgb  = rgb .* shade;

%% 5. Draw
fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [50 50 1600 900]);
ax  = axes(fig, 'Position', [0 0 1 1]);
image(ax, x, y, rgb);  set(ax, 'YDir', 'normal');  hold(ax, 'on');

lv = ceil(zl(1)/contourStep)*contourStep : contourStep : zl(2);
contour(ax, x, y, dtm, lv, 'LineColor', [0.08 0.12 0.22], 'LineWidth', 0.35);
lvI = ceil(zl(1)/indexStep)*indexStep : indexStep : zl(2);
contour(ax, x, y, dtm, lvI, 'LineColor', [0.08 0.12 0.22], 'LineWidth', 0.9);

plot(ax, xr, yr, '-', 'Color', [0.05 0.06 0.12], 'LineWidth', 7);   % dark halo
plot(ax, xr, yr, '-', 'Color', [1 1 1],          'LineWidth', 3.5); % route
plot(ax, xr(1),   yr(1),   'o', 'MarkerSize', 12, 'LineWidth', 2.5, ...
     'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.05 0.06 0.12]);
plot(ax, xr(end), yr(end), '^', 'MarkerSize', 16, 'LineWidth', 2.5, ...
     'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.05 0.06 0.12]);
hold(ax, 'off');

daspect(ax, [1 1 1]);  xlim(ax, xl);  ylim(ax, yl);
axis(ax, 'off');

%% 6. Export (axes only, so no white border)
if ~exist('figures', 'dir'), mkdir('figures'); end
exportgraphics(ax, outFile, 'Resolution', 300);
fprintf('Saved %s  (%s, w = %g, routes from %s)\n', outFile, destName, wPick, routeFile);

%% 7. 3D version: terrain block with the route draped on it
% Slightly larger crop than the 2D one, centred on the route
xc3 = mean([min(xr) max(xr)]);  yc3 = mean([min(yr) max(yr)]);
xl3 = xc3 + [-1 1] * diff(xl)/2 * crop3D;
yl3 = yc3 + [-1 1] * diff(yl)/2 * crop3D;
cI = find(x >= xl3(1) & x <= xl3(2));
rI = find(y >= yl3(1) & y <= yl3(2));
Xs = x(cI);  Ys = y(rI);  Zs = dtm(rI, cI);

% Elevation colours (same parula stretch idea as 2D, over this crop)
zl3 = [min(Zs(:)) max(Zs(:))];

% Route heights: sample the DEM under the (possibly smoothed) route,
% then lift the line slightly so the surface does not hide it
zr = interp2(x, fliplr(y), flipud(dtm), xr, yr, 'linear');   % interp2 wants increasing y
lift = 15 * vertExag;

fig3 = figure('Color', bg3D, 'Units', 'pixels', 'Position', [80 80 1600 900]);
ax3  = axes(fig3, 'Position', [0 0 1 1], 'Color', bg3D);
surf(ax3, Xs, Ys, Zs, Zs, 'EdgeColor', 'none', 'FaceColor', 'interp');
colormap(ax3, parula(256));  clim(ax3, zl3);
hold(ax3, 'on');
plot3(ax3, xr, yr, zr + lift,       '-', 'Color', [0.05 0.06 0.12], 'LineWidth', 7);
plot3(ax3, xr, yr, zr + 1.5*lift,   '-', 'Color', [1 1 1],          'LineWidth', 3.5);
plot3(ax3, xr(1),   yr(1),   zr(1)   + 2*lift, 'o', 'MarkerSize', 12, 'LineWidth', 2.5, ...
      'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.05 0.06 0.12]);
plot3(ax3, xr(end), yr(end), zr(end) + 2*lift, '^', 'MarkerSize', 16, 'LineWidth', 2.5, ...
      'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.05 0.06 0.12]);
hold(ax3, 'off');

daspect(ax3, [1 1 1/vertExag]);
axis(ax3, 'tight');  axis(ax3, 'off');
view(ax3, view3D);
camlight(ax3, 'headlight');  camlight(ax3, 'left');
lighting(ax3, 'gouraud');  material(ax3, 'dull');
camzoom(ax3, zoom3D);

exportgraphics(fig3, outFile3D, 'Resolution', 300, 'BackgroundColor', bg3D);
fprintf('Saved %s\n', outFile3D);
