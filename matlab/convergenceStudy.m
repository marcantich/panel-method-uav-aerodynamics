function conv = convergenceStudy(foil, Nlist, alpha_deg, c)
% CONVERGENCESTUDY  Global coefficients versus number of panels.
%
% INPUTS
%   foil       struct array  name, dir, pattern (sprintf pattern of the file name)
%   Nlist      panel numbers, e.g. [32 64 128 256 512] (the last one is the reference)
%   alpha_deg  angle of attack [deg]
%   c          (optional) chord, default 1
% OUTPUTS
%   conv       struct array, one per airfoil: N, Cl, Cl_p, Cm_c4, xcp, Cd_p, Cpmin,
%              relative errors errCl and errCm, and Cl for several Kutta rows Nel
%              (sensitivity check)
if nargin < 4
    c = 1.0;
end

nF = numel(foil);
nN = numel(Nlist);

for k = 1:nF
    conv(k).name = foil(k).name;
    conv(k).N = Nlist(:);
    for n = 1:nN
        [x, z] = readAirfoil(fullfile(foil(k).dir, sprintf(foil(k).pattern, Nlist(n))));
        panel = panelGeometry(x, z);
        a = getInfluenceCoefficient(panel);
        R = solveCSV(panel, a, alpha_deg, c);
        conv(k).Cl(n, 1) = R.Cl_KJ;
        conv(k).Cl_p(n, 1) = R.Cl_p;
        conv(k).Cm_c4(n, 1) = R.Cm_c4;
        conv(k).xcp(n, 1) = R.xcp;
        conv(k).Cd_p(n, 1) = R.Cd_p;
        conv(k).Cpmin(n, 1) = min(R.Cp);
    end
    conv(k).errCl = abs(conv(k).Cl-conv(k).Cl(end))/abs(conv(k).Cl(end));
    conv(k).errCm = abs(conv(k).Cm_c4-conv(k).Cm_c4(end))/abs(conv(k).Cm_c4(end));

    fprintf('\n[Convergence] %s, alpha=%g deg (ref N=%d)\n', ...
            conv(k).name, alpha_deg, Nlist(end));
    fprintf('   N     Cl_KJ     Cl_p    Cm_c4    x_cp      Cd_p    Cpmin    errCl    errCm\n');
    for n = 1:nN
        fprintf('%4d  %7.4f  %7.4f  %7.4f  %6.4f  %8.1e  %7.4f  %7.1e  %7.1e\n', conv(k).N(n), ...
                conv(k).Cl(n), conv(k).Cl_p(n), conv(k).Cm_c4(n), conv(k).xcp(n), ...
                conv(k).Cd_p(n), conv(k).Cpmin(n), conv(k).errCl(n), conv(k).errCm(n));
    end
end

% ---- Comparison plots (all airfoils in the same axes) ----
figure('Name', 'Convergence study', 'Position', [100 100 900 650]);
sty = {'o-', 's--', '^:', 'd-.'};
subplot(2, 2, 1); hold on;
for k = 1:nF, plot(conv(k).N, conv(k).Cl, sty{k}, 'DisplayName', conv(k).name); end
set(gca, 'XScale', 'log'); xticks(Nlist); grid on; box on; legend('Location', 'best');
xlabel('N'); ylabel('C_l'); title(sprintf('C_l (\\alpha=%g^\\circ)', alpha_deg));
subplot(2, 2, 2); hold on;
for k = 1:nF, plot(conv(k).N, conv(k).Cm_c4, sty{k}, 'DisplayName', conv(k).name); end
set(gca, 'XScale', 'log'); xticks(Nlist); grid on; box on; legend('Location', 'best');
xlabel('N'); ylabel('C_{m,1/4}'); title('C_{m,1/4}');
subplot(2, 2, 3); hold on;
for k = 1:nF, plot(conv(k).N(1:end-1), conv(k).errCl(1:end-1), sty{k}, 'DisplayName', conv(k).name); end
set(gca, 'XScale', 'log', 'YScale', 'log'); xticks(Nlist); grid on; box on; legend('Location', 'best');
xlabel('N'); ylabel('|C_l(N)-C_l(N_{ref})|/C_l(N_{ref})'); title('Relative error of C_l');
subplot(2, 2, 4); hold on;
for k = 1:nF, plot(conv(k).N, abs(conv(k).Cd_p), sty{k}, 'DisplayName', conv(k).name); end
set(gca, 'XScale', 'log', 'YScale', 'log'); xticks(Nlist); grid on; box on; legend('Location', 'best');
xlabel('N'); ylabel('|C_{d,p}|'); title('Pressure drag (should \rightarrow 0)');

% ---- Sensitivity to the Kutta row Nel (second finest mesh) ----
Nk = Nlist(max(1, nN-1));
fr = [1/8 1/4 3/8 1/2-1/Nk*2];
fprintf('\n[Kutta row sensitivity] N=%d, alpha=%g deg\n', Nk, alpha_deg);
for k = 1:nF
    [x, z] = readAirfoil(fullfile(foil(k).dir, sprintf(foil(k).pattern, Nk)));
    panel = panelGeometry(x, z); a = getInfluenceCoefficient(panel);
    Nels = round(fr*panel.N);
    Cl_nel = zeros(numel(Nels), 1);
    for m = 1:numel(Nels)
        Rm = solveCSV(panel, a, alpha_deg, c, Nels(m));
        Cl_nel(m) = Rm.Cl_KJ;
    end
    conv(k).Nel = Nels(:); conv(k).Cl_Nel = Cl_nel;
    fprintf('%s: ', conv(k).name);
    fprintf('Nel=%d -> Cl=%.4f   ', [Nels(:)'; Cl_nel']);
    fprintf('\n');
end

end
