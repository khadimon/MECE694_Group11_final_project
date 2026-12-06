function saveFigures(scriptName)
%SAVEFIGURES Export every open figure to figures/ as a 300 DPI PNG.
%   saveFigures('exposure_v1') saves the figure named 'Exposure v1' as
%   figures/ExposureV1_exposure_v1.png. The file name is the figure's Name
%   in CamelCase followed by the script that made it, so re-running a
%   script overwrites its own figures instead of creating new copies.
%   The original figures used in the report are kept in figures_ours/.
    figDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
    if ~exist(figDir, 'dir'), mkdir(figDir); end
    figs = findall(0, 'Type', 'figure');
    for f = 1:numel(figs)
        name  = strrep(figs(f).Name, '*', ' Star ');            % 'A* routes' -> AStarRoutes
        words = regexp(name, '[A-Za-z0-9]+', 'match');
        words = cellfun(@(w) [upper(w(1)) w(2:end)], words, 'UniformOutput', false);
        fname = [strjoin(words, '') '_' scriptName '.png'];
        exportgraphics(figs(f), fullfile(figDir, fname), 'Resolution', 300);
        fprintf('Saved figures/%s\n', fname);
    end
end
