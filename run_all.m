%% run_all.m
% MECE 694 Final Project - reproduce all results in order.
%
% Calls each script BY NAME with the project root as the current folder.
% (Don't use run('src/script.m'): run() temporarily changes the current folder
% to src/, so the scripts' 'data/...' paths stop pointing at the project's data/.)
%
% Each script starts with "clear; close all", so figures from one step are
% closed when the next starts. To inspect a step, run the lines one at a time.

cd(fileparts(mfilename('fullpath')));   % project root
addpath('src');

load_terrain          % -> data/terrain.mat
terrain_features      % -> data/features.mat
time_effort_models    % -> data/costs.mat
astar_routes          % -> data/routes.mat
search_comparison     % -> data/search_comparison.mat, figures/Search_*.png
exposure_v0           % -> data/exposure_v0.mat
exposure_v1           % -> data/exposure_v1.mat  (needs forrest_data/forrest_mask_30m.tif)
exposure_v2           % -> data/exposure_v2.mat  (needs exposure_v1.mat)
