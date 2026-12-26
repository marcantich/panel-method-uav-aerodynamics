function postTask1(data, res)
% POSTTASK1  POSTPROCESS of Task 1: console summary and figures (twist study).
%
% INPUTS
%   data   struct  from setupAircraft
%   res    struct  from task1_twist

wing = data.wing;   S = data.Gw.S;   CL_req = res.CL_req;
e_vec     = res.e_vec;   results = res.results;
theta_deg = rad2deg(res.thetas);
theta_opt = res.theta_opt;

%% ---- Console summary ----
fprintf('\n====== TASK 1: WING TWIST, CRITERION A (MAXIMUM e) ======\n');
fprintf('Design point: CL = %.4f (W = L), V = %.1f m/s\n', CL_req, data.fl.V);
fprintf('Sweep       : theta_t = %.1f ... %.1f deg (%d points)\n', theta_deg(1), theta_deg(end), numel(theta_deg));
fprintf('Untwisted   : e = %.5f\n', res.e0);
fprintf('Optimum     : theta_t = %.2f deg, e = %.5f, alpha = %.3f deg\n', ...
        rad2deg(theta_opt), res.e_max, rad2deg(res.alpha_opt));
fprintf('              CDi = %.6f, CDv = %.6f (gain in e: %+.2f %%)\n', ...
        res.out_opt.CDi, res.out_opt.CDv, 100*(res.e_max/res.e0 - 1));
if res.atEdge
    warning('Optimum at the edge of the theta_t range: extend the sweep.');
end

%% ---- FIG 1: Oswald efficiency e(theta_t) ----
figure; hold on; grid on;
plot(theta_deg, e_vec, 'o-', 'LineWidth', 1.5, 'MarkerSize', 6);
plot(rad2deg(theta_opt), res.e_max, 'r*', 'MarkerSize', 14);
xlabel('\theta_t [deg]');
ylabel('e = C_L^2 / (\pi AR C_{D_i})');
title(sprintf('Oswald efficiency vs twist (C_L = %.3f)', CL_req));
legend('e(\theta_t)', sprintf('max: \\theta_t = %.2f^\\circ, e = %.4f', rad2deg(theta_opt), res.e_max), ...
       'Location', 'southwest');

%% ---- FIG 2: spanwise c_l(y) for several twists + elliptical reference ----
figure; hold on; grid on;
idx_plot = round(linspace(1, numel(theta_deg), 9));   % ~9 representative curves
cmap     = lines(numel(idx_plot));
for ii = 1:numel(idx_plot)
    kk = idx_plot(ii);
    plot(res.results(kk).y, res.results(kk).cl, 'Color', cmap(ii, :), 'LineWidth', 1.3, ...
         'DisplayName', sprintf('\\theta_t = %.1f^\\circ', theta_deg(kk)));
end
plot(res.out_opt.y, res.out_opt.cl, 'r-', 'LineWidth', 2, ...
     'DisplayName', sprintf('optimum %.2f^\\circ', rad2deg(theta_opt)));

% Elliptical reference: cl_ell(y) = 4*S*CL / (pi*b*c(y)) * sqrt(1 - (2y/b)^2)
y_ref  = res.out_opt.y;
c_ref  = wing.cr + (wing.ct - wing.cr)*abs(2*y_ref/wing.b);   % chord does not depend on twist
cl_ell = 4*S*CL_req ./ (pi*wing.b*c_ref) .* sqrt(max(0, 1-(2*y_ref/wing.b).^2));
plot(y_ref, cl_ell, 'k--', 'LineWidth', 2, 'DisplayName', 'elliptical reference');
xlabel('y [m]'); ylabel('c_l(y)');
title(sprintf('c_l(y) distribution at C_L = %.3f', CL_req));
legend('Location', 'eastoutside');

%% ---- FIG 3 (optional): mesh convergence of e with Nw ----
if isfield(res, 'conv')
    cv = res.conv;
    figure('Position', [100 100 1200 480]);
    subplot(1, 2, 1); hold on; grid on;
    cmap_conv = lines(numel(cv.Ntest));
    for ii = 1:numel(cv.Ntest)
        plot(rad2deg(cv.thetas_conv), cv.e_curves{ii}, 'o-', 'Color', cmap_conv(ii, :), ...
             'LineWidth', 1.3, 'MarkerSize', 5, 'DisplayName', sprintf('N_w = %d', cv.Ntest(ii)));
    end
    xlabel('\theta_t [deg]'); ylabel('e = C_L^2 / (\pi AR C_{D_i})');
    title('(a) e(\theta_t) for each N_w'); legend('Location', 'eastoutside');

    subplot(1, 2, 2); grid on;
    loglog(cv.Ntest(1:end-1), abs(cv.e_max_N(1:end-1) - cv.e_inf), 's-', 'LineWidth', 1.3);
    xlabel('N_w'); ylabel('|e_{max}(N_w) - e_{max}(N_{ref})|');
    title('(b) Error of e_{max} vs N_w');
end
end
