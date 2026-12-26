function postTask2(data, res)
% POSTTASK2  POSTPROCESS of Task 2: console summary and figures (trim without slipstream).
%
% INPUTS
%   data   struct  from setupAircraft
%   res    struct  from task2_trim

tc = res.trimCoef;   h = res.hist;   sw = res.sweep;   o = res.out;

%% ---- Console summary ----
fprintf('\n================ TASK 2: TRIM (NO SLIPSTREAM) ================\n');
fprintf('Wing tip twist = %.2f deg, CL required = %.4f\n', rad2deg(res.theta_t), tc.CL_req);
fprintf('\nTrim: alpha = %.3f deg, ih = %.3f deg\n', rad2deg(res.alpha_lin), rad2deg(res.ih_lin));
fprintf('  Wing : CL=%.4f CDi=%.5f CDv=%.5f e=%.4f\n', o.w.CL, o.w.CDi, o.w.CDv, o.w.e);
fprintf('  Tail : CL=%.4f CDi=%.5f CDv=%.5f eps=%.3f deg\n', o.h.CL, o.h.CDi, o.h.CDv, rad2deg(o.eps));
fprintf('  Total (ref. Sw): CL=%.4f CD=%.5f\n', o.CL, o.CD);

fprintf('\n--- Iterative trim (fzero, Gauss-Seidel) ---\n');
fprintf('  k   alpha[deg]    ih[deg]      CL        Cm_cg      |da|/a     |dih|/ih\n');
for k = 1:h.nIter
    fprintf('%3d  %10.5f  %10.5f  %9.6f  %+10.2e  %9.2e  %9.2e\n', ...
            h.k(k), rad2deg(h.alpha(k)), rad2deg(h.ih(k)), h.CL(k), h.Cm(k), h.dAlphaRel(k), h.dIhRel(k));
end

fprintf('\n--- Linear (2x2) vs iterative trim ---\n');
fprintf('             linear       iterative     |diff| [deg]   rel. error\n');
fprintf('alpha [deg]  %10.5f   %10.5f   %12.2e   %8.3f %%\n', rad2deg(res.alpha_lin), rad2deg(res.alpha_it), ...
        rad2deg(abs(res.alpha_it-res.alpha_lin)), 100*res.errA_rel);
fprintf('ih    [deg]  %10.5f   %10.5f   %12.2e   %8.3f %%\n', rad2deg(res.ih_lin), rad2deg(res.ih_it), ...
        rad2deg(abs(res.ih_it-res.ih_lin)), 100*res.errI_rel);
if res.errA_rel < 0.01 && res.errI_rel < 0.01
    fprintf('=> Both methods agree within 1%%.\n');
else
    fprintf('=> WARNING: difference above 1%% (check linearity / ih close to 0).\n');
end
fprintf('Linear solution in full model: CL err = %.3f %%, Cm_cg = %+.2e\n', ...
        100*abs(res.y_lin(1)-tc.CL_req)/tc.CL_req, res.y_lin(2));
fprintf('Convergence factor: rho_theory = %+.4f, rho_observed = %+.4f, %d iterations, %d liftingLine calls\n', ...
        res.rho_th, res.rho_obs, h.nIter, h.nEval(end));

if res.isStable, stabStr = 'statically STABLE'; else, stabStr = 'statically UNSTABLE'; end
fprintf('Cm_alpha = %.4f 1/rad -> %s, static margin = %.2f %% MAC\n', res.Cm_alpha, stabStr, 100*res.SM);

%% ---- FIG 1: convergence of the iterative trim ----
figure('Name', 'Task2 trim convergence', 'Position', [100 100 920 600]);
subplot(2, 1, 1); hold on; grid on;
plot(h.k, rad2deg(h.alpha), 'o-', 'LineWidth', 2.2, 'MarkerSize', 9, 'DisplayName', 'iterative');
yline(rad2deg(res.alpha_lin), 'k--', 'LineWidth', 1.8, 'DisplayName', 'linear 2x2');
ylabel('\alpha [deg]'); legend('show', 'Location', 'best');
title('Iterative trim convergence'); xticks(h.k); set(gca, 'FontSize', 13);
padLimits(rad2deg([h.alpha; res.alpha_lin]));
subplot(2, 1, 2); hold on; grid on;
plot(h.k, rad2deg(h.ih), 's-', 'LineWidth', 2.2, 'MarkerSize', 9, 'DisplayName', 'iterative');
yline(rad2deg(res.ih_lin), 'k--', 'LineWidth', 1.8, 'DisplayName', 'linear 2x2');
xlabel('iteration'); ylabel('i_h [deg]'); legend('show', 'Location', 'best');
xticks(h.k); set(gca, 'FontSize', 13);
padLimits(rad2deg([h.ih; res.ih_lin]));

%% ---- FIG 2: CL(alpha) for several ih, with the trim point ----
plotTrimSweep(res, sw.CL, tc.CL_req, 'C_L', ...
              sprintf('C_{L,design} = %.3f', tc.CL_req));

%% ---- FIG 3: Cm_cg(alpha) for several ih (linear law of trimpoint) ----
plotTrimSweep(res, sw.Cm, 0, 'C_{m,cg}', 'C_{m,cg} = 0');
end

function padLimits(v)
% Y limits with a margin, so that the reference line does not fall on the axis.
ylim([min(v), max(v)] + [-0.1, 0.1]*(max(v) - min(v)));
end

function plotTrimSweep(res, Y, yTrim, yName, yText)
% One curve per ih (trim ih highlighted) and guide lines through the trim point:
% vertical from the alpha axis up to the point, horizontal at the target value.
sw     = res.sweep;
aTrim  = rad2deg(res.alpha_lin);   ihTrim = rad2deg(res.ih_lin);
xLim   = [sw.alpha_plot(1), sw.alpha_plot(end)];
cTrim  = [0.80 0.10 0.12];                                   % trim colour (red)
isTrim = abs(sw.ih_plot - ihTrim) < 1e-9;
cmap   = parula(numel(sw.ih_plot) + 1);                      % last (pale) colour unused

f = figure('Color', 'w', 'Position', [100 100 620 520]);
if exist('theme', 'file'), theme(f, 'light'); end
ax = axes(f); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
yRange = [min([Y(:); yTrim]), max([Y(:); yTrim])];
yLim   = yRange + [-0.08, 0.04]*diff(yRange);                % room for the alpha label
xlim(ax, xLim); ylim(ax, yLim);

hl = gobjects(1, numel(sw.ih_plot));
for i = 1:numel(sw.ih_plot)
    if isTrim(i)
        hl(i) = plot(ax, sw.alpha_plot, Y(i, :), 'Color', cTrim, 'LineWidth', 2.4, ...
                     'DisplayName', sprintf('i_h = %.2f^\\circ (trim)', sw.ih_plot(i)));
    else
        hl(i) = plot(ax, sw.alpha_plot, Y(i, :), 'Color', cmap(i, :), 'LineWidth', 1.1, ...
                     'DisplayName', sprintf('i_h = %.0f^\\circ', sw.ih_plot(i)));
    end
end

% Guide lines and trim point
plot(ax, [aTrim aTrim], [yLim(1) yTrim], 'k--', 'LineWidth', 1.4);
plot(ax, xLim, [yTrim yTrim], 'k--', 'LineWidth', 1.4);
hp = plot(ax, aTrim, yTrim, 'o', 'MarkerSize', 9, 'MarkerFaceColor', cTrim, ...
          'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'trim point');
text(ax, aTrim + 0.12, yLim(1) + 0.015*diff(yLim), sprintf('\\alpha_{trim} = %.2f^\\circ', aTrim), ...
     'VerticalAlignment', 'bottom', 'FontSize', 13, 'FontWeight', 'bold');
text(ax, xLim(2) - 0.12, yTrim - 0.015*diff(yLim), yText, 'HorizontalAlignment', 'right', ...
     'VerticalAlignment', 'top', 'FontSize', 13, 'FontWeight', 'bold');

set(ax, 'FontSize', 13, 'XTick', ceil(xLim(1)):floor(xLim(2)), 'Layer', 'bottom');
xlabel(ax, '\alpha [deg]'); ylabel(ax, yName);
legend(ax, [hl hp], 'Location', 'southoutside', 'NumColumns', 4, 'FontSize', 11);
end
