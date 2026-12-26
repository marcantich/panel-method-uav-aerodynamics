function plotResults(panel, R, name)
% PLOTRESULTS  Cp distribution on the lower and upper surfaces.
%
% INPUTS
%   panel   struct  from panelGeometry
%   R       struct  from solveCSV
%   name    (optional) figure name
if nargin < 3, name = 'Cp distribution'; end
figure('Name', name);
h = panel.N/2;                       % panels 1..N/2 lower, N/2+1..N upper surface
plot(panel.xc(1:h), R.Cp(1:h), 'b-', 'LineWidth', 1.5, 'DisplayName', 'Lower surface');
hold on;
plot(panel.xc(h+1:end), R.Cp(h+1:end), 'r--', 'LineWidth', 1.5, 'DisplayName', 'Upper surface');
hold off;
legend('Location', 'best');
xlim([0 1]); set(gca, 'YDir', 'reverse'); grid on; box on;
title(sprintf('Pressure coefficient, \\alpha = %g^\\circ', R.alpha));
xlabel('x/c'); ylabel('C_p');
end
