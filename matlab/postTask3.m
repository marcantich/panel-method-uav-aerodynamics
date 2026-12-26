function postTask3(data, res)
% POSTTASK3  POSTPROCESS of Task 3: console summary and figures (trim and power
%            with the propeller slipstream). No new lifting-line solves.
%
% INPUTS
%   data   struct  from setupAircraft
%   res    struct  from task3_slipstream

h = res.hist;   D = res.D;   D0 = res.base.D;   o = res.out;   o0 = res.base.out;
y = res.Gw.y;   bemt = data.bemt;

%% ---- Console summary ----
fprintf('\n================ TASK 3: TRIM AND POWER WITH SLIPSTREAM ================\n');
fprintf('--- Power loop (T = D/2) ---\n');
fprintf('  k    T[N]        n[rpm]     alpha[deg]    ih[deg]      D[N]      D/2 - T [N]\n');
for k = 1:numel(h.k)
    fprintf('%3d  %9.5f  %10.2f  %10.5f  %10.5f  %9.4f  %+10.2e\n', h.k(k), h.T(k), h.n(k), ...
            rad2deg(h.alpha(k)), rad2deg(h.ih(k)), h.D(k), h.resT(k));
end
if res.converged, fprintf('=> Converged.\n'); else, fprintf('=> WARNING: not converged.\n'); end

fprintf('\n                          no slipstream   slipstream\n');
row = @(name, a, b) fprintf('%-24s  %12.4f   %10.4f\n', name, a, b);
row('alpha [deg]',            rad2deg(res.base.alpha), rad2deg(res.alpha));
row('ih [deg]',               rad2deg(res.base.ih),    rad2deg(res.ih));
row('CL wing',                o0.w.CL,   o.w.CL);
row('Cm_c4 wing',             o0.w.Cm_c4, o.w.Cm_c4);
row('downwash at tail [deg]', rad2deg(o0.eps), rad2deg(o.eps));
row('Parasite wing [N]',      D0.wing,   D.wing);
row('Parasite h. tail [N]',   D0.htail,  D.htail);
row('Parasite v. tail [N]',   D0.vtail,  D.vtail);
row('Fuselage [N]',           D0.fus,    D.fus);
row('Miscellaneous [N]',      D0.misc,   D.misc);
row('Parasite TOTAL [N]',     D0.par,    D.par);
row('Induced [N]',            D0.ind,    D.ind);
row('TOTAL drag [N]',         D0.total,  D.total);
row('L/D',                    D0.LD,     D.LD);

fprintf('\nOperating point: n = %.1f rpm, T = %.3f N per propeller, V_W = %.4f m/s\n', res.n, res.T, res.V_W);
fprintf('Required power : %.1f W per propeller, TOTAL = %.1f W  (D*V/P = %.3f)\n', ...
        res.P_prop, res.P_total, D.total*data.fl.V/res.P_total);

%% ---- Check with the iterative trim (Method 2) ----
ck = res.check;
fprintf('\nCheck: iterative trim with the final Q: alpha = %.5f deg, ih = %.5f deg (%d iterations)\n', ...
        rad2deg(ck.alpha_it), rad2deg(ck.ih_it), ck.nIter);
fprintf('       |diff| vs linear: %.1e deg, %.1e deg; residuals CL-CLreq = %+.1e, Cm = %+.1e\n', ...
        rad2deg(abs(ck.alpha_it-res.alpha)), rad2deg(abs(ck.ih_it-res.ih)), ...
        ck.y(1)-data.CL_req, ck.y(2));

%% ---- Static stability ----
s0 = res.base.stab;   s1 = res.stab;
fprintf('\n--- Static longitudinal stability (fixed rpm) ---\n');
row('CL_alpha [1/rad]',       s0.CL_a,   s1.CL_a);
row('  wing CLw_alpha',       s0.CLw_a,  s1.CLw_a);
row('  tail CLh_alpha (Sw)',  s0.CLh_a,  s1.CLh_a);
row('d eps / d alpha [-]',    s0.eps_a,  s1.eps_a);
row('Cm_alpha [1/rad]',       s0.Cm_a,   s1.Cm_a);
row('  wing contribution',    s0.Cmw_a,  s1.Cmw_a);
row('  tail contribution',    s0.Cmh_a,  s1.Cmh_a);
row('Static margin [% MAC]',  100*s0.SM, 100*s1.SM);
row('Neutral point [m]',      s0.x_np,   s1.x_np);

%% ---- FIG 1: convergence of the power loop ----
figure('Name', 'Task3 power loop');
subplot(2, 1, 1); plot(h.k, h.n, 'o-'); grid on; xticks(h.k);
ylabel('n [rpm]'); title('Power loop convergence');
subplot(2, 1, 2); semilogy(h.k, abs(h.resT), 's-'); grid on; xticks(h.k);
xlabel('iteration'); ylabel('|D/2 - T| [N]');

%% ---- FIG 2: local velocity on the wing ----
figure('Name', 'Task3 wing velocity'); hold on; grid on;
plot(y, data.fl.V*ones(size(y)), 'k--', 'LineWidth', 1.2, 'DisplayName', 'no slipstream');
plot(y, res.Q, 'r', 'LineWidth', 1.5, 'DisplayName', 'slipstream');
xlabel('y [m]'); ylabel('Q [m/s]'); title('Local velocity on the wing');
legend('show', 'Location', 'best');

%% ---- FIG 3: circulation and sectional lift coefficient ----
figure('Name', 'Task3 spanwise loading', 'Position', [100 100 920 600]);
subplot(2, 1, 1); hold on; grid on;
plot(y, o0.w.Gamma, 'k--', 'LineWidth', 2.2, 'DisplayName', 'no slipstream');
plot(y, o.w.Gamma,  'r',   'LineWidth', 2.4, 'DisplayName', 'slipstream');
wakeEdges(data.prop);
ylabel('\Gamma [m^2/s]'); title('Spanwise loading at trim');
legend('show', 'Location', 'south'); set(gca, 'FontSize', 13);
subplot(2, 1, 2); hold on; grid on;
plot(y, o0.w.cl, 'k--', 'LineWidth', 2.2);
plot(y, o.w.cl,  'r',   'LineWidth', 2.4);
wakeEdges(data.prop);
xlabel('y [m]'); ylabel('c_l (local Q)'); set(gca, 'FontSize', 13);

%% ---- FIG 4: drag breakdown ----
figure('Name', 'Task3 drag breakdown');
vals = [D0.wing D0.htail D0.vtail D0.fus D0.misc D0.ind D0.total; ...
        D.wing  D.htail  D.vtail  D.fus  D.misc  D.ind  D.total].';
bar(vals); grid on;
set(gca, 'XTickLabel', {'wing', 'h. tail', 'v. tail', 'fuselage', 'misc.', 'induced', 'TOTAL'});
ylabel('D [N]'); title('Drag breakdown');
legend({'no slipstream', 'slipstream'}, 'Location', 'northwest');

%% ---- FIG 5: BEMT table and operating point ----
figure('Name', 'Task3 operating point', 'Position', [100 100 920 600]);
n = linspace(bemt(1, 1), bemt(end, 1), 200);
cols   = [3 2 4];                                    % T, P, V_W
labels = {'T per propeller [N]', 'P per propeller [W]', 'V_W [m/s]'};
op     = [res.T, res.P_prop, res.V_W];
for j = 1:3
    subplot(3, 1, j); hold on; grid on;
    plot(n, interp1(bemt(:, 1), bemt(:, cols(j)), n, 'pchip'), 'b', 'LineWidth', 2.2, 'DisplayName', 'pchip');
    plot(bemt(:, 1), bemt(:, cols(j)), 'ko', 'LineWidth', 1.6, 'MarkerSize', 8, 'DisplayName', 'BEMT table');
    plot(res.n, op(j), 'rp', 'MarkerSize', 15, 'MarkerFaceColor', 'r', 'DisplayName', 'operating point');
    ylabel(labels{j}); set(gca, 'FontSize', 12);
    if j == 1, title('Propeller operating point'); legend('show', 'Location', 'northwest'); end
end
xlabel('n [rpm]');

%% ---- FIG 6: Cm_cg(alpha) with and without slipstream (full model) ----
sw = res.sweep;   aDeg = rad2deg(sw.alpha);
figure('Name', 'Task3 stability'); hold on; grid on;
plot(aDeg, sw.Cm(1, :), 'k--o', 'LineWidth', 1.2, 'DisplayName', ...
     sprintf('no slipstream (i_h = %.2f^\\circ, SM = %.1f%%)', rad2deg(res.base.ih), 100*s0.SM));
plot(aDeg, sw.Cm(2, :), 'r-s', 'LineWidth', 1.5, 'DisplayName', ...
     sprintf('slipstream (i_h = %.2f^\\circ, SM = %.1f%%)', rad2deg(res.ih), 100*s1.SM));
yline(0, 'k:', 'HandleVisibility', 'off');
plot(rad2deg(res.base.alpha), 0, 'ko', 'MarkerFaceColor', 'k', 'HandleVisibility', 'off');
plot(rad2deg(res.alpha), 0, 'ro', 'MarkerFaceColor', 'r', 'HandleVisibility', 'off');
xlabel('\alpha [deg]'); ylabel('C_{m,cg}'); title('Pitching moment about the c.g.');
legend('show', 'Location', 'northeast');
end

function wakeEdges(prop)
% Dotted vertical lines at the edges of the two wake strips.
for yp = [-prop.bp, prop.bp]
    xline(yp - prop.R, ':', 'HandleVisibility', 'off');
    xline(yp + prop.R, ':', 'HandleVisibility', 'off');
end
end
