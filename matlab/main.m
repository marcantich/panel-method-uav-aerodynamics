% main.m  -  Part 1: 2D constant-strength vortex (CSV) panel method
%   1) PREPROCESS : configuration, geometry, influence matrix (once per airfoil)
%   2) PROCESS    : panel method solved for every angle of attack
%   3) POSTPROCESS: coefficients, linear fits, aerodynamic center, plots
%   4) CONVERGENCE STUDY in the number of panels
%   5) COMPRESSIBILITY: critical Mach (Karman-Tsien) and Cl(M) at alpha = 4 deg
%   6) SAVE airfoilData.mat for Part 2 and export the figures
clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(here);
figDir = fullfile(here, '..', 'figures', 'part1');
if ~isfolder(figDir), mkdir(figDir); end

%% =========================== 1) PREPROCESS ===========================
c        = 1.0;              % chord
N        = 256;              % number of panels (working discretization)
aoa_list = 0:0.5:8;          % angles of attack [deg]

dataDir = fullfile(here, 'AirfoilNodes');
foil(1).name    = 'NACA0012';
foil(1).dir     = fullfile(dataDir, 'NACA0012NodesDataFiles');
foil(1).pattern = 'NACA0012_N_%d.txt';        % file name pattern (N = panels)
foil(2).name    = 'SD7062';
foil(2).dir     = fullfile(dataDir, 'SD7062NodesDataFiles');
foil(2).pattern = 'SD7062_%d.txt';

for k = 1:numel(foil)
    [x, z]            = readAirfoil(fullfile(foil(k).dir, sprintf(foil(k).pattern, N)));
    foil(k).panel    = panelGeometry(x, z);
    foil(k).a        = getInfluenceCoefficient(foil(k).panel);  % independent of alpha

    % Check plot: airfoil, control points and outward normals
    figure('Name', [foil(k).name ' geometry'], 'Position', [100 100 900 300]);
    plot(x, z, 'LineWidth', 1.5, 'DisplayName', 'Airfoil'); hold on;
    plot(foil(k).panel.xc, foil(k).panel.zc, '.', 'DisplayName', 'Control points');
    quiver(foil(k).panel.xc, foil(k).panel.zc, foil(k).panel.sa, foil(k).panel.ca, ...
           0.5, 'DisplayName', 'Outward normal');
    hold off; axis equal; grid on; box on; legend('Location', 'best');
    title([foil(k).name ' (N=' num2str(N) ')']);
    xlabel('x/c'); ylabel('z/c');
end

%% ============================ 2) PROCESS =============================
for k = 1:numel(foil)
    for i = 1:numel(aoa_list)
        foil(k).R(i) = solveCSV(foil(k).panel, foil(k).a, aoa_list(i), c);
    end
end

%% ========================== 3) POSTPROCESS ===========================
for k = 1:numel(foil)
    R = foil(k).R;
    foil(k).aoa    = aoa_list(:);
    foil(k).Cl     = [R.Cl_KJ]';
    foil(k).Cl_p   = [R.Cl_p]';
    foil(k).Cd_p   = [R.Cd_p]';
    foil(k).Cm_c4  = [R.Cm_c4]';
    foil(k).Cm_LE  = [R.Cm_LE]';
    foil(k).xcp    = [R.xcp]';
    foil(k).Cn     = [R.Cz]';

    % Slopes, zero-lift angle and aerodynamic center
    S = aerodynamicCenter(foil(k).aoa, foil(k).Cl, foil(k).Cm_LE, foil(k).Cm_c4, foil(k).Cn);
    foil(k).S = S;

    fprintf('\n=================================================================\n');
    fprintf(' %s   (N = %d panels, alpha = %g to %g deg)\n', foil(k).name, N, ...
            aoa_list(1), aoa_list(end));
    fprintf('=================================================================\n');
    fprintf(' Lift slope      dCl/dalpha    = %8.5f /deg   (%.4f /rad, 2*pi = %.4f)\n', ...
            S.a0_deg, S.a0_rad, 2*pi);
    fprintf(' Zero-lift angle alpha_L0      = %8.4f deg\n', S.alphaL0);
    fprintf(' Moment slope    dCm_c4/dalpha = %8.5f /deg   (%.4f /rad)\n', ...
            S.dCm_c4_deg, S.dCm_c4_rad);
    fprintf(' Aerodyn. center x_ac/c        = %8.4f       (Cm_ac = %.5f)\n', S.xac, S.Cm_ac);
    pC4 = polyfit(foil(k).Cn, foil(k).Cm_c4, 1);
    pL  = polyfit(foil(k).Cl, foil(k).Cm_LE, 1);
    fprintf(' Check x_ac = 1/4 - dCm_c4/dCn = %8.4f\n', 0.25-pC4(1));
    fprintf(' Fit against Cl instead of Cn  : x_ac/c = %.4f (Cm_ac = %.5f)\n', -pL(1), pL(2));
    fprintf(' Check over sweep: max|Cl_KJ - Cl_p| = %.1e,  max|Cd_p| = %.1e\n', ...
            max(abs(foil(k).Cl-foil(k).Cl_p)), max(abs(foil(k).Cd_p)));
    fprintf('   alpha     Cl        Cn       Cm_c4     Cm_LE     x_cp\n');
    for i = 1:2:numel(aoa_list)
        fprintf('  %5.1f  %8.4f  %8.4f  %8.5f  %8.5f  %8.4f\n', aoa_list(i), foil(k).Cl(i), ...
                foil(k).Cn(i), foil(k).Cm_c4(i), foil(k).Cm_LE(i), foil(k).xcp(i));
    end

    % Lift and drag in wind and airfoil axes at alpha = 4 deg
    j4 = find(aoa_list == 4);
    fprintf('\n Lift and drag axes check (alpha = 4 deg)\n');
    fprintf('   %-34s %8s %9s\n', '', 'Lift', 'Drag');
    fprintf('   %-34s %8.4f %9s\n', 'Kutta-Joukowski', R(j4).Cl_KJ, '-');
    fprintf('   %-34s %8.4f %9.4f\n', 'Pressures, wind axes', R(j4).Cl_p, R(j4).Cd_p);
    fprintf('   %-34s %8.4f %9.4f\n', 'Pressures, airfoil axes (Cz, Cx)', R(j4).Cz, R(j4).Cx);

    % ---- Plots: Cl, Cm_c4 and x_cp versus alpha ----
    figure('Name', [foil(k).name ' coefficients'], 'Position', [100 100 1200 360]);
    subplot(1, 3, 1);
    plot(foil(k).aoa, foil(k).Cl, 'o', foil(k).aoa, polyval(S.pCl, foil(k).aoa), '-');
    grid on; xlabel('\alpha [deg]'); ylabel('C_l');
    legend('Panel method', 'Linear fit', 'Location', 'best');
    title(sprintf('C_l  (a_0 = %.4f /deg)', S.a0_deg));
    subplot(1, 3, 2);
    plot(foil(k).aoa, foil(k).Cm_c4, 'o', foil(k).aoa, polyval(S.pCm, foil(k).aoa), '-');
    grid on; xlabel('\alpha [deg]'); ylabel('C_{m,1/4}');
    legend('Panel method', 'Linear fit', 'Location', 'best');
    title(sprintf('C_{m,1/4}  (slope = %.2e /deg)', S.dCm_c4_deg));
    subplot(1, 3, 3);
    plot(foil(k).aoa, foil(k).xcp, 'o-'); hold on;
    yline(S.xac, '--', sprintf('x_{ac}/c = %.4f', S.xac)); hold off; grid on;
    xlabel('\alpha [deg]'); ylabel('x/c'); title('Center of pressure');
    legend('x_{cp}/c', 'x_{ac}/c', 'Location', 'best');
    sgtitle(foil(k).name);

    % ---- Cp distributions at alpha = 0, 4, 8 deg ----
    figure('Name', [foil(k).name ' Cp'], 'Position', [100 100 1200 360]);
    aCp = [0 4 8]; h = foil(k).panel.N/2;
    for j = 1:3
        iA = find(aoa_list == aCp(j));
        subplot(1, 3, j);
        plot(foil(k).panel.xc(1:h), R(iA).Cp(1:h), 'b-',...
             foil(k).panel.xc(h+1:end), R(iA).Cp(h+1:end), 'r--', 'LineWidth', 1.3);
        set(gca, 'YDir', 'reverse'); grid on; box on; xlim([0 1]);
        xlabel('x/c'); ylabel('C_p');
        title(sprintf('\\alpha = %g^\\circ,  C_l = %.3f', aCp(j), R(iA).Cl_KJ));
        legend('Lower surface', 'Upper surface', 'Location', 'southeast');
    end
    sgtitle([foil(k).name ' pressure coefficient (N = ' num2str(N) ')']);
end

% ---- Moment about the LE versus Cn (aerodynamic center regression) ----
figure('Name', 'Aerodynamic center regression', 'Position', [100 100 900 360]);
for k = 1:numel(foil)
    subplot(1, 2, k);
    plot(foil(k).Cn, foil(k).Cm_LE, 'o', foil(k).Cn, polyval(foil(k).S.pAC, foil(k).Cn), '-');
    grid on; xlabel('C_n'); ylabel('C_{m,LE}');
    title(sprintf('%s: x_{ac}/c = %.4f, C_{m,ac} = %.4f', foil(k).name, ...
          foil(k).S.xac, foil(k).S.Cm_ac));
    legend('Panel method', 'Least-squares fit', 'Location', 'best');
end

%% ======================= 4) CONVERGENCE STUDY ========================
Nlist      = [32 64 128 256 512];
alpha_conv = 4;                               % [deg]
conv = convergenceStudy(foil, Nlist, alpha_conv, c);

%% ======================== 5) COMPRESSIBILITY =========================
% ---- 5.1 Critical Mach number (item 2) ----
% The first point to become sonic is the one with the most negative Cp,
% Cp0_min = min(Cp); criticalMach() marches in M until KT(Cp0_min) = Cp*.
aoa_M = [0 4 8];
fprintf('\n=================================================================\n');
fprintf(' CRITICAL MACH NUMBER (Karman-Tsien)\n');
fprintf('=================================================================\n');
fprintf('   %-10s %8s %10s %8s %8s\n', 'Airfoil', 'alpha', 'Cp0_min', 'x/c', 'Mcr');
for k = 1:numel(foil)
    for j = 1:3
        i_a = find(aoa_list == aoa_M(j));
        [Cp0_min, iMin] = min(foil(k).R(i_a).Cp);
        foil(k).Cp0_min(j) = Cp0_min;
        foil(k).Mcr(j) = criticalMach(Cp0_min);
        fprintf('   %-10s %6g deg %10.4f %8.4f %8.4f\n', ...
                foil(k).name, aoa_M(j), Cp0_min, foil(k).panel.xc(iMin), foil(k).Mcr(j));
    end
end

% ---- 5.2 Intersection plot: Cp_KT(M) and Cp*(M) ----
for k = 1:numel(foil)
    figure('Name', [foil(k).name ' critical Mach'], 'Position', [100 100 1200 360]);
    for j = 1:3
        % Mach window around Mcr (K-T is singular at high M for very negative Cp0)
        Mv = max(0.15, foil(k).Mcr(j)-0.2):0.002:min(0.9, foil(k).Mcr(j)+0.15);
        Cp_KT = zeros(size(Mv)); Cp_star = zeros(size(Mv));
        for m = 1:numel(Mv)
            Cp_KT(m) = karmanTsien(foil(k).Cp0_min(j), Mv(m));
            Cp_star(m) = cpCritical(Mv(m));
        end
        subplot(1, 3, j);
        plot(Mv, Cp_KT, 'b-', Mv, Cp_star, 'r--', ...
             foil(k).Mcr(j), cpCritical(foil(k).Mcr(j)), 'ko', 'LineWidth', 1.3);
        set(gca, 'YDir', 'reverse'); grid on;
        xlabel('M_\infty'); ylabel('C_p');
        title(sprintf('%s, \\alpha=%g^\\circ, M_{cr}=%.4f', foil(k).name, aoa_M(j), foil(k).Mcr(j)));
        legend('C_{p,min} (K-T)', 'C_p^*', 'M_{cr}', 'Location', 'best');
    end
end

% ---- 5.3 Compressible lift, SD7062, alpha = 4 deg (item 3) ----
% Each incompressible panel Cp0 is corrected with Karman-Tsien for every
% M = Mcr - dM and integrated again; Prandtl-Glauert is shown for comparison.
kS  = 2;                                           % SD7062 in the foil list
i_4 = find(aoa_list == 4);
Mcr4 = foil(kS).Mcr(2);                            % Mcr at alpha = 4 deg
dM  = [0.15 0.10 0.05 0];
Cl0 = foil(kS).R(i_4).Cl_p;
fprintf('\n=================================================================\n');
fprintf(' %s COMPRESSIBLE LIFT, alpha = 4 deg  (incompressible Cl = %.4f)\n', ...
        foil(kS).name, Cl0);
fprintf('=================================================================\n');
fprintf('   %-14s %8s %14s %16s\n', '', 'M_inf', 'Cl Karman-Tsien', 'Cl Prandtl-Glauert');
for m = 1:4
    Mm(m) = Mcr4-dM(m);
    Cl_KT(m) = compressibleLift(foil(kS).R(i_4).Cp, foil(kS).panel, 4, Mm(m), c);
    Cl_PG(m) = Cl0/sqrt(1-Mm(m)^2);
    if dM(m) == 0
        label = 'Mcr';
    else
        label = sprintf('Mcr - %.2f', dM(m));
    end
    fprintf('   %-14s %8.4f %15.4f %16.4f\n', label, Mm(m), Cl_KT(m), Cl_PG(m));
end
Mfine = 0:0.01:Mcr4; Cl_KTf = zeros(size(Mfine));
for m = 1:numel(Mfine)
    Cl_KTf(m) = compressibleLift(foil(kS).R(i_4).Cp, foil(kS).panel, 4, Mfine(m), c);
end
figure('Name', 'SD7062 Cl vs Mach', 'Position', [100 100 600 420]);
plot(Mfine, Cl_KTf, 'b-', Mfine, Cl0./sqrt(1-Mfine.^2), 'r--', Mm, Cl_KT, 'bo', 'LineWidth', 1.3);
grid on; xlabel('M_\infty'); ylabel('C_l'); title('SD7062, \alpha = 4^\circ');
legend('Karman-Tsien', 'Prandtl-Glauert', 'Requested M_\infty', 'Location', 'northwest');

%% ====================== 6) SAVE DATA FOR PART 2 ======================
% Only what Part 2 needs: linear Cl-alpha fit and moment data of each airfoil.
% Units: a0 [1/rad], alphaL0 [deg], Cm_ac [-], xac [x/c].
for k = 1:numel(foil)
    AF.(foil(k).name).a0_rad  = foil(k).S.a0_rad;
    AF.(foil(k).name).a0_deg  = foil(k).S.a0_deg;
    AF.(foil(k).name).alphaL0 = foil(k).S.alphaL0;     % [deg]
    AF.(foil(k).name).Cm_ac   = foil(k).S.Cm_ac;
    AF.(foil(k).name).xac     = foil(k).S.xac;
    AF.(foil(k).name).aoa     = foil(k).aoa;           % sweep (for reference)
    AF.(foil(k).name).Cl      = foil(k).Cl;
    AF.(foil(k).name).Cm_c4   = foil(k).Cm_c4;
end
AF.N = N;
save(fullfile(here, 'airfoilData.mat'), 'AF');
fprintf('\nSaved airfoilData.mat (N = %d) for Part 2.\n', N);

% Export every named figure to the report folder
figs = findobj('Type', 'figure');
for f = figs'
    exportgraphics(f, fullfile(figDir, [regexprep(f.Name, '\W+', '_') '.png']), 'Resolution', 200);
end
fprintf('Figures exported to %s\n', figDir);
