function outFile = saveFigSVG(fig, name, subDir)
%SAVEFIGSVG Save a figure as a vector SVG in the repo's results folder.
%
%   saveFigSVG              saves the current figure as results/figure_N.svg
%   saveFigSVG(fig)         saves FIG (handle or figure number)
%   saveFigSVG(fig, name)   saves as results/<name>.svg
%   saveFigSVG(fig, name, subDir)   saves as results/<subDir>/<name>.svg
%
%   The results folder is found relative to this file
%   (<repo>/functions/plotting -> <repo>/results), so it works from any working directory.

    if nargin < 1 || isempty(fig), fig = gcf; end
    if isnumeric(fig), fig = figure(fig); end

    if nargin < 2 || strlength(string(name)) == 0
        if ~isempty(fig.Name)
            name = fig.Name;
        else
            name = sprintf('figure_%d', fig.Number);
        end
    end
    name = regexprep(char(name), '\.svg$', '', 'ignorecase');
    name = regexprep(name, '[<>:"/\\|?*\s]+', '_');   % filename-safe

    repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));   % functions/plotting -> repo
    outDir   = fullfile(repoRoot, 'results');
    if nargin >= 3 && strlength(string(subDir)) > 0, outDir = fullfile(outDir, char(subDir)); end
    if ~isfolder(outDir), mkdir(outDir); end
    outFile  = fullfile(outDir, [name '.svg']);

    drawnow;
    set(fig, 'PaperPositionMode', 'auto');
    try
        print(fig, outFile, '-dsvg', '-vector');     % R2022b+
    catch
        print(fig, outFile, '-dsvg', '-painters');   % older releases
    end
    fprintf('Figure saved: %s\n', outFile);
end
