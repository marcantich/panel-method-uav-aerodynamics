% testCylinder.m - Verification of the panel solver against the exact potential
% flow around a circular cylinder (diameter = chord = 1, Kutta point at (1,0)).
%   Exact: gamma-sheet equivalent of a cylinder with circulation chosen so that
%   (1,0) is a stagnation point:
%       Cp = 1-4(sin(phi-alpha)+sin(alpha))^2,   Cl = 4*pi*sin(alpha),   Cd = 0
%   phi = polar angle of the control point measured from the cylinder centre.
clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(here);
figDir = fullfile(here, '..', 'figures', 'part1');
if ~isfolder(figDir), mkdir(figDir); end

c       = 1.0;
dirCyl  = fullfile(here, 'AirfoilNodes', 'CylinderNodesDataFiles');
Nlist   = [32 64 128 256 512];
exactCp = @(phi, al) 1-4*(sin(phi-al)+sin(al)).^2;   % phi, al in rad

%% ---- A) Cp distribution, N = 512, alpha = -20 deg ----
N = 512; alpha_deg = -20; alpha = deg2rad(alpha_deg);
[x, z]  = readAirfoil(fullfile(dirCyl, sprintf('CYLINDER_N_%d.txt', N)));
panel  = panelGeometry(x, z);
a      = getInfluenceCoefficient(panel);
R      = solveCSV(panel, a, alpha_deg, c);
phi    = atan2(panel.zc, panel.xc-0.5);
Cp_ex  = exactCp(phi, alpha);
Cl_ex  = 4*pi*sin(alpha);
[eMax, iMax] = max(abs(R.Cp-Cp_ex));
fprintf(' Cylinder, N = %d, alpha = %g deg\n', N, alpha_deg);
fprintf('   Cl (K-J)       = %9.4f   (exact %.4f)\n', R.Cl_KJ, Cl_ex);
fprintf('   Cl (pressures) = %9.4f   (exact %.4f)\n', R.Cl_p, Cl_ex);
fprintf('   Cd (pressures) = %9.2e   (exact 0)\n', R.Cd_p);
fprintf('   max|Cp - Cp_exact| = %.2e at phi = %.1f deg\n', eMax, rad2deg(phi(iMax)));
fprintf('   rms(Cp - Cp_exact) = %.2e\n', sqrt(mean((R.Cp-Cp_ex).^2)));

[phiS, iS] = sort(rad2deg(phi));
phiF = linspace(-pi, pi, 1000);

fig = figure('Name', 'Cylinder verification', 'Position', [100 100 1100 750]);
subplot(2, 2, 1);
plot(phiF*180/pi, exactCp(phiF, alpha), 'k-', 'LineWidth', 1.4, 'DisplayName', 'Exact'); hold on;
plot(phiS, R.Cp(iS), 'r.', 'MarkerSize', 6, 'DisplayName', 'Panel method');
hold off; grid on; box on; set(gca, 'YDir', 'reverse'); xlim([-180 180]);
xlabel('\phi [deg]'); ylabel('C_p'); legend('Location', 'south');
title(sprintf('C_p, N=%d, \\alpha=%g^\\circ', N, alpha_deg));
subplot(2, 2, 2);
semilogy(phiS, max(abs(R.Cp(iS)-Cp_ex(iS)), 1e-9), 'b-');
grid on; box on; xlim([-180 180]);
xlabel('\phi [deg]'); ylabel('|C_p - C_p^{exact}|');
title('Pointwise error (largest at the suction peak)');

%% ---- B) Lift versus alpha, N = 512 ----
alist = -20:5:20; Cl_KJ = zeros(size(alist)); Cl_pr = Cl_KJ;
for i = 1:numel(alist)
    Ri = solveCSV(panel, a, alist(i), c);
    Cl_KJ(i) = Ri.Cl_KJ; Cl_pr(i) = Ri.Cl_p;
end
Cl_exs = 4*pi*sind(alist);
fprintf('\n   alpha     Cl_exact     Cl_KJ     Cl_pressure\n');
for i = 1:numel(alist)
    fprintf('  %5.0f   %9.4f  %9.4f  %9.4f\n', alist(i), Cl_exs(i), Cl_KJ(i), Cl_pr(i));
end
subplot(2, 2, 3);
plot(alist, Cl_exs, 'k-', 'LineWidth', 1.4, 'DisplayName', 'Exact 4\pi sin\alpha'); hold on;
plot(alist, Cl_KJ, 'ro', 'DisplayName', 'Panel, Kutta-Joukowski');
plot(alist, Cl_pr, 'bs', 'DisplayName', 'Panel, pressures'); hold off;
grid on; box on; legend('Location', 'northwest');
xlabel('\alpha [deg]'); ylabel('C_l'); title(sprintf('Lift of the cylinder, N=%d', N));

%% ---- C) Convergence in N at alpha = -20 deg ----
eCp = zeros(size(Nlist)); eCl = eCp; eCd = eCp;
for n = 1:numel(Nlist)
    [xn, zn] = readAirfoil(fullfile(dirCyl, sprintf('CYLINDER_N_%d.txt', Nlist(n))));
    pn = panelGeometry(xn, zn); an = getInfluenceCoefficient(pn);
    Rn = solveCSV(pn, an, alpha_deg, c);
    phin = atan2(pn.zc, pn.xc-0.5);
    eCp(n) = sqrt(mean((Rn.Cp-exactCp(phin, alpha)).^2));
    eCl(n) = abs(Rn.Cl_KJ-Cl_ex)/abs(Cl_ex);
    eCd(n) = abs(Rn.Cd_p);
end
fprintf('\n   N     rms(Cp err)   |Cl err|/|Cl|     |Cd|\n');
for n = 1:numel(Nlist)
    fprintf('  %4d   %9.2e    %9.2e    %9.2e\n', Nlist(n), eCp(n), eCl(n), eCd(n));
end
ordCp = diff(log(eCp))./diff(log(Nlist)); ordCl = diff(log(eCl))./diff(log(Nlist));
fprintf('   observed order (Cp rms): %s\n', num2str(-ordCp, '%.2f '));
fprintf('   observed order (Cl)    : %s\n', num2str(-ordCl, '%.2f '));
subplot(2, 2, 4);
loglog(Nlist, eCp, 'ro-', Nlist, eCl, 'bs-', Nlist, eCd, 'g^-', Nlist, eCp(1)*(Nlist(1)./Nlist), 'k--');
grid on; box on; xticks(Nlist);
xlabel('N'); ylabel('error');
legend('rms(C_p) error', '|C_l| relative error', '|C_d|', 'O(1/N)', 'Location', 'southwest');
title('Convergence for the cylinder');

exportgraphics(fig, fullfile(figDir, 'Cylinder_verification.png'), 'Resolution', 200);
