% validationChecks.m - Step-by-step validation of Part 1 (run after main.m is
% available). Each block checks one stage of the code against an independent
% reference: contour geometry, symmetry, NACA 0012 reference values, thin-airfoil
% theory for the SD7062 and the compressibility correction limits.
clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(here);
c = 1; N = 256;
dataDir = fullfile(here, 'AirfoilNodes');
fN = fullfile(dataDir, 'NACA0012NodesDataFiles', sprintf('NACA0012_N_%d.txt', N));
fS = fullfile(dataDir, 'SD7062NodesDataFiles', sprintf('SD7062_%d.txt', N));
[xN, zN] = readAirfoil(fN); pN = panelGeometry(xN, zN); aN = getInfluenceCoefficient(pN);
[xS, zS] = readAirfoil(fS); pS = panelGeometry(xS, zS); aS = getInfluenceCoefficient(pS);

%% ---- V1) Contour geometry: closure, orientation and enclosed area ----
fprintf('=== V1 Geometry (N=%d) ===\n', N);
for k = 1:2
    if k == 1, p = pN; nm = 'NACA0012'; else, p = pS; nm = 'SD7062'; end
    clos = [sum(p.l.*p.ca) sum(p.l.*p.sa)];                 % closed contour -> 0
    A2   = sum((p.xc.*p.sa+p.zc.*p.ca).*p.l);               % int n.r ds = 2*Area (>0: outward)
    tmax = max(interp1(p.x(p.N/2+1:end), p.z(p.N/2+1:end), linspace(0.01, 0.99, 200)) ...
              -interp1(p.x(p.N/2+1:-1:1), p.z(p.N/2+1:-1:1), linspace(0.01, 0.99, 200)));
    fprintf('  %-9s sum(l*cos)=%8.1e sum(l*sin)=%8.1e  area=%.5f  t_max/c=%.4f  (n.r integral/2=%.5f)\n', ...
            nm, clos(1), clos(2), polyarea(p.x, p.z), tmax, A2/2);
end

%% ---- V2) Antisymmetry of the symmetric airfoil: Cl(-a) = -Cl(a), Cp upper(a) = Cp lower(-a) ----
fprintf('\n=== V2 NACA0012 symmetry ===\n');
Rp = solveCSV(pN, aN, 4, c); Rm = solveCSV(pN, aN, -4, c);
h = pN.N/2;
fprintf('  Cl(+4)=%.5f  Cl(-4)=%.5f  sum=%.1e\n', Rp.Cl_KJ, Rm.Cl_KJ, Rp.Cl_KJ+Rm.Cl_KJ);
fprintf('  max|Cp_upper(+4) - Cp_lower(-4)| = %.1e (mirrored panels)\n', ...
        max(abs(Rp.Cp(h+1:end)-flipud(Rm.Cp(1:h)))));
R0 = solveCSV(pN, aN, 0, c);
fprintf('  alpha=0: Cl=%.1e  Cm_c4=%.1e  max|Cp(upper)-Cp(lower mirrored)|=%.1e\n', ...
        R0.Cl_KJ, R0.Cm_c4, max(abs(R0.Cp(h+1:end)-flipud(R0.Cp(1:h)))));

%% ---- V3) NACA 0012 against the reference values of the lecture slides ----
fprintf('\n=== V3 NACA0012 reference values ===\n');
aoa = [0 2 4 6];
fprintf('  alpha   Cl      Cp0_min   x/c(min)   Mcr\n');
for i = 1:numel(aoa)
    Ri = solveCSV(pN, aN, aoa(i), c);
    [cpm, im] = min(Ri.Cp);
    fprintf('  %4g  %7.4f  %8.4f  %8.4f  %7.4f\n', aoa(i), Ri.Cl_KJ, cpm, pN.xc(im), criticalMach(cpm));
end

%% ---- V4) SD7062 against thin-airfoil theory (camber line extracted from the contour) ----
fprintf('\n=== V4 SD7062 vs thin-airfoil theory ===\n');
[~, iLE] = min(xS);
xl = xS(iLE:-1:1);  zl = zS(iLE:-1:1);                   % lower surface, LE -> TE
xu = xS(iLE:end);   zu = zS(iLE:end);                    % upper surface, LE -> TE
[xl, il] = unique(xl); zl = zl(il); [xu, iu] = unique(xu); zu = zu(iu);
M = 2000; th = linspace(0, pi, M+1); th = (th(1:end-1)+th(2:end))/2; dth = pi/M;
xt = (1-cos(th))/2;
zcam = (interp1(xu, zu, xt, 'pchip')+interp1(xl, zl, xt, 'pchip'))/2;
dzdx = gradient(zcam, xt);
alphaL0_thin = -(1/pi)*sum(dzdx.*(cos(th)-1))*dth;      % [rad]
A1 = (2/pi)*sum(dzdx.*cos(th))*dth;  A2 = (2/pi)*sum(dzdx.*cos(2*th))*dth;
cm_thin = (pi/4)*(A2-A1);                                % Cm about c/4 (= Cm_ac)
Rs = zeros(17, 1); Cl = Rs; Cm4 = Rs; CmLE = Rs; Cn = Rs; aoaS = (0:0.5:8)';
for i = 1:17
    Ri = solveCSV(pS, aS, aoaS(i), c);
    Cl(i) = Ri.Cl_KJ; Cm4(i) = Ri.Cm_c4; CmLE(i) = Ri.Cm_LE; Cn(i) = Ri.Cz;
end
S = aerodynamicCenter(aoaS, Cl, CmLE, Cm4, Cn);
fprintf('  alpha_L0 : thin %.3f deg | panel %.3f deg\n', rad2deg(alphaL0_thin), S.alphaL0);
fprintf('  Cm_c4    : thin %.4f     | panel Cm_ac %.4f\n', cm_thin, S.Cm_ac);
fprintf('  Cl_alpha : thin 2pi=%.4f | panel %.4f /rad (+%.1f%%)\n', 2*pi, S.a0_rad, 100*(S.a0_rad/(2*pi)-1));
fprintf('  x_ac/c   : thin 0.2500   | panel %.4f\n', S.xac);

%% ---- V5) Compressibility correction: limits of Karman-Tsien ----
fprintf('\n=== V5 Karman-Tsien limits (SD7062, alpha=4) ===\n');
R4 = solveCSV(pS, aS, 4, c); Cl0 = R4.Cl_p;
fprintf('  M     Cl_KT     Cl_PG     KT/PG-1\n');
for Mi = [0 0.05 0.1 0.2 0.3]
    ClKT = compressibleLift(R4.Cp, pS, 4, Mi, c);
    ClPG = Cl0/sqrt(1-Mi^2);
    fprintf('  %4.2f  %7.4f  %7.4f  %8.1e\n', Mi, ClKT, ClPG, ClKT/ClPG-1);
end
fprintf('  Cp*(0.7)=%.4f (known value -0.779),  Cp*(1)=%.1e (must vanish)\n', ...
        cpCritical(0.7), cpCritical(1));
