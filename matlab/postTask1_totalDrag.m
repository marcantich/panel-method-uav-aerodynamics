function postTask1_totalDrag(data, res1, res)
% POSTTASK1_TOTALDRAG  POSTPROCESS of Task 1, minimum total wing drag CDi + CDv:
%                      console comparison with the Oswald criterion and figures.
%
% INPUTS
%   data   struct  from setupAircraft
%   res1   struct  from task1_twist
%   res    struct  from task1_totalDrag

wing = data.wing;   S = data.Gw.S;   CL_req = res.CL_req;
theta_deg = rad2deg(res.thetas);
tD = rad2deg(res.theta_opt);                      % min CDi + CDv
tE = rad2deg(res1.theta_opt);                     % min CDi (max e)
cE = res.cases(2);   cD = res.cases(3);

cInd = [0.00 0.45 0.74];   cVis = [0.85 0.33 0.10];   cTot = [0.80 0.10 0.12];

%% ---- Console summary ----
fprintf('\n===== TASK 1: COMPARISON OF TWIST CRITERIA (ISOLATED WING) =====\n');
fprintf('%-18s %8s %7s %8s %9s %9s %9s %8s\n', ...
        'Criterion', 'theta_t', 'alpha', 'e', 'CDi', 'CDv', 'CD', 'D [N]');
for k = 1:numel(res.cases)
    c = res.cases(k);
    fprintf('%-18s %8.2f %7.2f %8.4f %9.6f %9.6f %9.6f %8.3f\n', ...
            c.name, rad2deg(c.theta_t), rad2deg(c.alpha), c.e, c.CDi, c.CDv, c.CD, c.D);
end
fprintf('Angles in deg.\n');
if res.atEdge
    warning('Optimum at the edge of the theta_t range: extend the sweep.');
end

%% ---- FIG A: the two contributions and their sum versus twist ----
f = lightFigure('Task1 drag vs twist', [100 100 700 760]);
tl = tiledlayout(f, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
Y     = {res.CDi, res.CDv, res.CD};
col   = {cInd, cVis, cTot};
label = {'C_{D_i}', 'C_{D_v}', 'C_{D_i} + C_{D_v}'};
for j = 1:3
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, theta_deg, Y{j}, 'Color', col{j}, 'LineWidth', 2);
    xline(ax, tE, '--', 'Color', cInd, 'LineWidth', 1.2);
    xline(ax, tD, '-', 'Color', cTot, 'LineWidth', 1.2);
    if j == 1
        plot(ax, tE, cE.CDi, 'o', 'Color', cInd, 'MarkerFaceColor', cInd, 'MarkerSize', 8);
        text(ax, tE - 0.08, max(Y{j}), sprintf('min C_{D_i}: %.2f^\\circ', tE), ...
             'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Color', cInd);
    elseif j == 3
        plot(ax, tD, cD.CD, 'p', 'Color', cTot, 'MarkerFaceColor', cTot, 'MarkerSize', 13);
        text(ax, tD + 0.08, max(Y{j}), sprintf('min total: %.2f^\\circ', tD), ...
             'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'Color', cTot);
    end
    ylabel(ax, label{j}); set(ax, 'FontSize', 12);
    ax.YAxis.Exponent = 0;   ytickformat(ax, '%.5f');
end
xlabel(ax, '\theta_t [deg]');
title(tl, sprintf('Wing drag vs twist (C_L = %.3f)', CL_req), 'FontWeight', 'bold');

%% ---- FIG B: change of each contribution with respect to the untwisted wing ----
c0 = res.cases(1);   count = 1e4;                 % drag counts
f = lightFigure('Task1 drag variation', [100 100 760 520]);
ax = axes(f); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
plot(ax, theta_deg, count*(res.CDi - c0.CDi), 'Color', cInd, 'LineWidth', 2, 'DisplayName', '\Delta C_{D_i} (induced)');
plot(ax, theta_deg, count*(res.CDv - c0.CDv), 'Color', cVis, 'LineWidth', 2, 'DisplayName', '\Delta C_{D_v} (viscous)');
plot(ax, theta_deg, count*(res.CD  - c0.CD),  'Color', cTot, 'LineWidth', 2.6, 'DisplayName', '\Delta (C_{D_i} + C_{D_v})');
plot(ax, tE, count*(cE.CDi - c0.CDi), 'o', 'MarkerSize', 8, 'MarkerFaceColor', cInd, ...
     'MarkerEdgeColor', 'k', 'DisplayName', sprintf('min C_{D_i}: %.2f^\\circ', tE));
plot(ax, tD, count*(cD.CD - c0.CD), 'p', 'MarkerSize', 14, 'MarkerFaceColor', cTot, ...
     'MarkerEdgeColor', 'k', 'DisplayName', sprintf('min total: %.2f^\\circ', tD));
yline(ax, 0, 'k:', 'HandleVisibility', 'off');
xlabel(ax, '\theta_t [deg]'); ylabel(ax, 'change w.r.t. \theta_t = 0 [drag counts]');
title(ax, sprintf('Influence of each contribution (C_L = %.3f)', CL_req));
legend(ax, 'Location', 'north'); set(ax, 'FontSize', 12);

%% ---- FIG C: spanwise c_l(y), selected twist highlighted ----
f = lightFigure('Task1 drag cl distribution', [100 100 940 560]);
ax = axes(f); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
idx  = round(linspace(1, numel(theta_deg), 9));
cmap = parula(numel(idx) + 1);
for ii = 1:numel(idx)
    kk = idx(ii);
    plot(ax, res1.results(kk).y, res1.results(kk).cl, 'Color', cmap(ii, :), 'LineWidth', 1.1, ...
         'DisplayName', sprintf('\\theta_t = %.1f^\\circ', theta_deg(kk)));
end
plot(ax, res.out_opt.y, res.out_opt.cl, 'Color', cTot, 'LineWidth', 2.6, ...
     'DisplayName', sprintf('selected %.2f^\\circ (min total)', tD));
plot(ax, res1.out_opt.y, res1.out_opt.cl, '--', 'Color', cInd, 'LineWidth', 1.6, ...
     'DisplayName', sprintf('%.2f^\\circ (min C_{D_i})', tE));
y_ref  = res.out_opt.y;
c_ref  = wing.cr + (wing.ct - wing.cr)*abs(2*y_ref/wing.b);
cl_ell = 4*S*CL_req ./ (pi*wing.b*c_ref) .* sqrt(max(0, 1-(2*y_ref/wing.b).^2));
plot(ax, y_ref, cl_ell, 'k--', 'LineWidth', 2, 'DisplayName', 'elliptical reference');
xlabel(ax, 'y [m]'); ylabel(ax, 'c_l(y)');
title(ax, sprintf('c_l(y) distribution at C_L = %.3f', CL_req));
legend(ax, 'Location', 'eastoutside'); set(ax, 'FontSize', 12);

%% ---- FIG D (optional): mesh convergence ----
if isfield(res, 'conv')
    cv = res.conv;   N = cv.Ntest;
    f = lightFigure('Task1 drag convergence', [100 100 1100 780]);
    tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax = nexttile(tl, [1 2]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    cm = lines(numel(N));
    for ii = 1:numel(N)
        plot(ax, rad2deg(cv.thetas_conv), cv.CD_curves{ii}, 'o-', 'Color', cm(ii, :), ...
             'LineWidth', 1.3, 'MarkerSize', 5, 'DisplayName', sprintf('N_w = %d', N(ii)));
    end
    xlabel(ax, '\theta_t [deg]'); ylabel(ax, 'C_{D_i} + C_{D_v}');
    title(ax, '(a) Wing drag vs twist for each N_w');
    legend(ax, 'Location', 'eastoutside'); set(ax, 'FontSize', 12);

    ax = nexttile(tl);
    loglog(ax, N(1:end-1), abs(cv.CD_min_N(1:end-1) - cv.CD_min_N(end)), 's-', 'LineWidth', 1.5);
    grid(ax, 'on'); xlim(ax, [N(1) N(end-1)]);
    xlabel(ax, 'N_w'); ylabel(ax, '|C_{D,min}(N_w) - C_{D,min}(N_{ref})|');
    title(ax, sprintf('(b) Error of the minimum drag (N_{ref} = %d)', N(end)));
    set(ax, 'FontSize', 12, 'XTick', N(1:end-1));

    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, N, rad2deg(cv.theta_N), 'p-', 'Color', cTot, 'LineWidth', 1.5, 'MarkerSize', 10, ...
         'MarkerFaceColor', cTot, 'DisplayName', 'min C_{D_i} + C_{D_v}');
    if isfield(res1, 'conv') && isequal(res1.conv.Ntest, N)
        plot(ax, N, rad2deg(res1.conv.theta_max_N), 'o--', 'Color', cInd, 'LineWidth', 1.3, ...
             'DisplayName', 'min C_{D_i} (max e)');
    end
    set(ax, 'XScale', 'log', 'XTick', N, 'FontSize', 12); xlim(ax, [N(1) N(end)]);
    xlabel(ax, 'N_w'); ylabel(ax, 'optimum \theta_t [deg]');
    title(ax, '(c) Optimum twist vs N_w'); legend(ax, 'Location', 'northeast');

    fprintf('\nMesh convergence of the minimum wing drag:\n');
    fprintf('  Nw   theta_t[deg]      CDi        CDv        CD         e      CD(0)\n');
    for ii = 1:numel(N)
        fprintf('%4d   %10.3f   %9.6f  %9.6f  %9.6f  %7.4f  %9.6f\n', N(ii), rad2deg(cv.theta_N(ii)), ...
                cv.CDi_N(ii), cv.CDv_N(ii), cv.CD_min_N(ii), cv.e_N(ii), cv.CD0_N(ii));
    end
end
end

function f = lightFigure(name, pos)
% LIGHTFIGURE  Named figure with white background (light theme if available).
f = figure('Name', name, 'Color', 'w', 'Position', pos);
if exist('theme', 'file'), theme(f, 'light'); end
end
