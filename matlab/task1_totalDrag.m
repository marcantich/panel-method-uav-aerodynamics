function res = task1_totalDrag(data, res1, opts)
% TASK1_TOTALDRAG  PROCESS of Task 1, selection criterion: tip twist of the ISOLATED
%                  WING that minimizes its total drag CDi + CDv at the cruise CL
%                  (no tail). No plots, no prints.
%
% task1_twist (maximum Oswald efficiency, i.e. minimum CDi) counts only the induced
% drag; this function adds the viscous drag of the SD7062 polar. For every theta_t,
% alpha is re-trimmed so that the wing-only CL equals CL_req.
%
% INPUTS
%   data   struct from setupAircraft
%   res1   struct from task1_twist (twist grid and its solutions, Oswald optimum)
%   opts   (optional) struct fields
%             runConvergence   mesh convergence with Nw (costly)          (false)
%             stepConv         use every stepConv-th theta in its curves  (5)
%             Ntest            Nw values of the study                     (2.^(3:9))
% OUTPUTS
%   res   struct with
%   thetas [rad], CDi, CDv, CD   sweep on the grid of task1_twist
%   theta_opt [rad], alpha_opt [rad], CD_min, out_opt (wing-only output at optimum)
%   atEdge, CL_req
%   cases   struct array [1 x 3]: untwisted, min CDi, min CDi + CDv, with fields
%           name, theta_t, alpha [rad], e, CDi, CDv, CD, D [N]
%   conv    struct, only if runConvergence: Ntest, thetas_conv, CD_curves,
%           theta_N [rad], CD_min_N, CDi_N, CDv_N, e_N, CD0_N

if nargin < 3, opts = struct(); end
runConvergence = getOpt(opts, 'runConvergence', false);
stepConv       = getOpt(opts, 'stepConv', 5);
Ntest          = getOpt(opts, 'Ntest', 2.^(3:9));

thetas = res1.thetas;
CDi = [res1.results.CDi];
CDv = [res1.results.CDv];
CD  = CDi + CDv;

%% ---- Refinement around the best grid point ----
[~, iMin] = min(CD);
lo = thetas(max(iMin-1, 1));   hi = thetas(min(iMin+1, numel(thetas)));
theta_opt = fminbnd(@(t) wingDrag(data, data.Nw, t), lo, hi, optimset('TolX', 5e-5));
[~, opt, out_opt] = wingDrag(data, data.Nw, theta_opt);

%% ---- Wing results with each twist ----
names = {'Untwisted', 'Min CDi (max e)', 'Min CDi + CDv'};
th    = [0, res1.theta_opt, theta_opt];
for k = numel(th):-1:1
    [~, c] = wingDrag(data, data.Nw, th(k));
    c.name = names{k};
    cases(k) = c;
end

res = struct('thetas', thetas, 'CDi', CDi, 'CDv', CDv, 'CD', CD, ...
             'theta_opt', theta_opt, 'alpha_opt', opt.alpha, 'CD_min', opt.CD, ...
             'out_opt', out_opt, 'atEdge', iMin == 1 || iMin == numel(thetas), ...
             'CL_req', data.CL_req, 'cases', cases);

%% ---- Optional: convergence of the optimum with Nw ----
if runConvergence
    thetas_conv = thetas(1:stepConv:end);            % the CD(theta) curve is smooth
    nN = numel(Ntest);
    CD_curves = cell(1, nN);
    [theta_N, CD_min_N, CDi_N, CDv_N, e_N, CD0_N] = deal(zeros(1, nN));

    for ii = 1:nN
        N = Ntest(ii);
        CD_curves{ii} = arrayfun(@(t) wingDrag(data, N, t), thetas_conv);

        th_o = fminbnd(@(t) wingDrag(data, N, t), min(thetas), max(thetas), ...
                       optimset('TolX', 1e-5));
        [~, c] = wingDrag(data, N, th_o);
        theta_N(ii)  = th_o;
        CD_min_N(ii) = c.CD;
        CDi_N(ii)    = c.CDi;
        CDv_N(ii)    = c.CDv;
        e_N(ii)      = c.e;
        CD0_N(ii)    = wingDrag(data, N, 0);
    end
    res.conv = struct('Ntest', Ntest, 'thetas_conv', thetas_conv, 'CD_curves', {CD_curves}, ...
                      'theta_N', theta_N, 'CD_min_N', CD_min_N, 'CDi_N', CDi_N, ...
                      'CDv_N', CDv_N, 'e_N', e_N, 'CD0_N', CD0_N);
end
end

function [CD, c, out] = wingDrag(data, N, theta_t)
% WINGDRAG  Isolated wing with N horseshoes, trimmed to CL_req for a given tip twist.
Gw = wingGeometry(data.wing, N, theta_t);
Pw = aeroParams(data.AF.SD7062, data.CdSD, data.wing.inc, data.fl.V*ones(N, 1));
f  = @(a) liftingLineWingOnly(Gw, Pw, a).CL - data.CL_req;
alpha = fzero(f, [deg2rad(-4), deg2rad(12)]);
out = liftingLineWingOnly(Gw, Pw, alpha);
CD  = out.CDi + out.CDv;
c = struct('name', '', 'theta_t', theta_t, 'alpha', alpha, 'e', out.e, ...
           'CDi', out.CDi, 'CDv', out.CDv, 'CD', CD, 'D', CD*data.fl.q*Gw.S);
end

function v = getOpt(s, name, default)
% GETOPT  Value of the field name of the struct s, or default if it is missing or empty.
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end
