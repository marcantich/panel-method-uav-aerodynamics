function make_readme_figures(what)
% MAKE_README_FIGURES  Regenerates the figures and animations used in README.md
%
%   1) Part 1 (main.m, testCylinder.m): figures exported to figures/part1
%   2) Part 2 (main_Part2.m): every open figure exported to figures/part2
%   3) Flow field around the SD7062 from the panel solution (flowFieldCSV):
%      static figure at alpha = 4 deg and an angle-of-attack sweep as a GIF
% From the repo root:  >> addpath tools; make_readme_figures
%                       >> make_readme_figures('flow')   % only step 3
if nargin < 1, what = 'all'; end

[root, src, figdir] = paths();
set(groot, 'defaultFigureColor', 'w');
addpath(src);

if strcmp(what, 'all')
%% 1) Part 1
run(fullfile(src, 'testCylinder.m'));   close all
[~, src] = paths();                     % the scripts call clear
run(fullfile(src, 'main.m'));           close all
[~, src] = paths();

%% 2) Part 2
run(fullfile(src, 'main_Part2.m'));
[root, src, figdir] = paths();          % the scripts call clear
export_all(fullfile(figdir, 'part2'));
close all
end

%% 3) Flow field around the SD7062
addpath(src);
N = 256;  c = 1;
[x, z] = readAirfoil(fullfile(src, 'AirfoilNodes', 'SD7062NodesDataFiles', sprintf('SD7062_%d.txt', N)));
panel  = panelGeometry(x, z);
a      = getInfluenceCoefficient(panel);

% Consistency check: field Cp just outside the surface vs the surface Cp of solveCSV
R   = solveCSV(panel, a, 4, c);
d   = 1e-4;                                       % offset along the outward normal
[~, ~, Cpf] = flowFieldCSV(panel, R.gamma, 4, panel.xc + d*panel.sa, panel.zc + d*panel.ca);
mask = panel.xc > 0.02 & panel.xc < 0.95;         % away from LE/TE singular points
fprintf('flowFieldCSV check: max |Cp_field - Cp_surface| = %.2e (2%%-95%% chord)\n', ...
        max(abs(Cpf(mask) - R.Cp(mask))));

[X, Z] = meshgrid(linspace(-0.5, 1.6, 420), linspace(-0.55, 0.55, 220));

% Static figure at alpha = 4 deg
f = figure('Position', [100 100 1100 470], 'Visible', 'off');
draw_flow(panel, a, X, Z, 4, c);
exportgraphics(f, fullfile(figdir, 'SD7062_flow_alpha4.png'), 'Resolution', 200);
close(f);

% GIF: alpha sweep forth and back
alphas = [-4:0.5:10, 9.5:-0.5:-3.5];
gif = fullfile(figdir, 'SD7062_alpha_sweep.gif');
f = figure('Position', [100 100 1000 430], 'Visible', 'off');
for i = 1:numel(alphas)
    clf(f);
    draw_flow(panel, a, X, Z, alphas(i), c);
    fr = getframe(f);
    [A, map] = rgb2ind(imresize(fr.cdata, [NaN 860]), 256, 'nodither');
    if i == 1
        imwrite(A, map, gif, 'gif', 'LoopCount', Inf, 'DelayTime', 0.12);
    else
        imwrite(A, map, gif, 'gif', 'WriteMode', 'append', 'DelayTime', 0.12);
    end
end
close(f);
fprintf('README figures written to %s\n', figdir);
end


function draw_flow(panel, a, X, Z, alpha, c)
% Left: Cp field + streamlines. Right: surface -Cp distribution.
    R = solveCSV(panel, a, alpha, c);
    [U, W, Cp] = flowFieldCSV(panel, R.gamma, alpha, X, Z);

    t = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax1 = nexttile(t, [1 2]);
    cmax = 1.5;                                    % symmetric scale: Cp = 0 is white
contourf(ax1, X, Z, max(min(Cp, cmax), -cmax), linspace(-cmax, cmax, 31), 'LineStyle', 'none'); hold(ax1, 'on');
    colormap(ax1, flipud(redblue(256))); clim(ax1, [-cmax cmax]);
    cb = colorbar(ax1); cb.Label.String = 'C_p';
    zs = linspace(-0.5, 0.5, 34);
    hs = streamline(ax1, X, Z, U, W, X(1)*ones(size(zs)), zs);
    set(hs, 'Color', [0.1 0.1 0.1], 'LineWidth', 0.6);
    fill(ax1, panel.x, panel.z, [0.25 0.25 0.25], 'EdgeColor', 'k');
    axis(ax1, 'equal'); axis(ax1, [X(1) X(end) Z(1) Z(end)]);
    xlabel(ax1, 'x/c'); ylabel(ax1, 'z/c');
    title(ax1, sprintf('SD7062, vortex panel method (N = %d), \\alpha = %.1f^\\circ', panel.N, alpha));

    ax2 = nexttile(t);
    half = floor(panel.N/2);                       % TE -> lower -> LE -> upper -> TE
    plot(ax2, panel.xc(half+1:end), -R.Cp(half+1:end), 'r-', 'LineWidth', 1.4); hold(ax2, 'on');
    plot(ax2, panel.xc(1:half),     -R.Cp(1:half),     'b-', 'LineWidth', 1.4);
    grid(ax2, 'on'); box(ax2, 'on'); xlim(ax2, [0 1]); ylim(ax2, [-1.5 4]);
    xlabel(ax2, 'x/c'); ylabel(ax2, '-C_p');
    legend(ax2, {'upper', 'lower'}, 'Location', 'northeast');
    title(ax2, sprintf('C_l = %.3f', R.Cl_KJ));
end

function cmap = redblue(n)
% Diverging blue-white-red colormap (no toolbox needed)
    x = linspace(0, 1, n)';
    cmap = [min(1, 2*x), 1 - abs(2*x - 1), min(1, 2 - 2*x)];
    cmap = 0.15 + 0.85*cmap;
end

function export_all(dirOut)
    if ~isfolder(dirOut), mkdir(dirOut); end
    figs = findobj('Type', 'figure');
    for f = figs'
        name = f.Name;  if isempty(name), name = sprintf('figure_%d', f.Number); end
        exportgraphics(f, fullfile(dirOut, [regexprep(name, '\W+', '_') '.png']), 'Resolution', 200);
    end
    fprintf('Exported %d figures to %s\n', numel(figs), dirOut);
end

function [root, src, figdir] = paths()
    root   = fileparts(fileparts(mfilename('fullpath')));
    src    = fullfile(root, 'matlab');
    figdir = fullfile(root, 'figures');
end
