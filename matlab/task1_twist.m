function res = task1_twist(data, opts)
% TASK1_TWIST  PROCESS of Task 1, comparison criterion: wing twist that maximizes the Oswald efficiency
%              e = CL^2/(pi*AR*CDi) of the wing at the cruise CL. No plots, no prints.
%
% For every tip twist theta_t, alpha is re-trimmed so that the wing-only CL equals
% CL_req = W/(q*Sw) (the tail lift is ~0.6 % of the weight), and e is evaluated at
% that CL. A coarse grid shows the shape of e(theta_t); the optimum is then refined
% with a bounded scalar search (fminbnd).
%
% INPUTS
%   data   struct from setupAircraft
%   opts   (optional) struct fields
%             theta_deg_grid   twist grid [deg]                       (-4:0.1:0)
%             runConvergence   mesh convergence of e with Nw (costly) (false)
%             stepConv         use every stepConv-th theta for the e(theta) curves of the study (5)
%             Ntest            Nw values for the convergence study    ([30 60 120 240 480])
% OUTPUTS
%   res   struct with
%   thetas [rad], results (struct array: theta_t, e, cl, y, CDi, CDv), e_vec, iMax,
%   theta_opt [rad], e_max, alpha_opt [rad], e0 (untwisted), out_opt (wing-only output
%   at the optimum), atEdge (true if the optimum is at the edge of the grid),
%   CL_req, conv (struct, only if runConvergence).

if nargin < 2, opts = struct(); end
theta_deg_grid = getOpt(opts, 'theta_deg_grid', -4:0.1:0);
runConvergence = getOpt(opts, 'runConvergence', false);
stepConv       = getOpt(opts, 'stepConv', 5);
Ntest          = getOpt(opts, 'Ntest', [30 60 120 240 480]);

wing = data.wing;   fl = data.fl;   Nw = data.Nw;
CL_req = data.CL_req;
thetas = deg2rad(theta_deg_grid(:)).';

%% ---- Coarse grid: alpha re-trimmed to CL_req for each twist ----
results = repmat(struct('theta_t', [], 'e', [], 'cl', [], 'y', [], 'CDi', [], 'CDv', []), 1, numel(thetas));

for k = 1:numel(thetas)
    th = thetas(k);

    % geometry with twist
    Gw_aux = wingGeometry(wing, Nw, th);
    Pw = aeroParams(data.AF.SD7062, data.CdSD, wing.inc, fl.V*ones(Nw, 1));

    f = @(a) liftingLineWingOnly(Gw_aux, Pw, a).CL - CL_req;
    alpha_trim = fzero(f, [deg2rad(-4), deg2rad(12)]);

    out = liftingLineWingOnly(Gw_aux, Pw, alpha_trim);

    results(k).theta_t = th;
    results(k).e = out.e;
    results(k).cl = out.cl;
    results(k).y = out.y;
    results(k).CDi = out.CDi;      % also used by task1_totalDrag
    results(k).CDv = out.CDv;
end

e_vec = [results.e];
[~, iMax] = max(e_vec);

%% ---- Refinement around the best grid point ----
lo = thetas(max(iMax-1, 1));   hi = thetas(min(iMax+1, numel(thetas)));
theta_opt = fminbnd(@(t) -wingAtCL(wing, Nw, t, Pw, CL_req).e, lo, hi, optimset('TolX', 1e-4));
[out_opt, alpha_opt] = wingAtCL(wing, Nw, theta_opt, Pw, CL_req);
e0 = wingAtCL(wing, Nw, 0, Pw, CL_req).e;            % untwisted reference

res = struct('thetas', thetas, 'results', results, 'e_vec', e_vec, 'iMax', iMax, ...
             'theta_opt', theta_opt, 'e_max', out_opt.e, 'alpha_opt', alpha_opt, ...
             'e0', e0, 'out_opt', out_opt, ...
             'atEdge', iMax == 1 || iMax == numel(thetas), 'CL_req', CL_req);

%% ---- Optional: convergence of e with Nw (costly) ----
if runConvergence
    thetas_conv    = thetas(1:stepConv:end);         % coarse grid: the e(theta) curve is smooth
    e_curves    = cell(size(Ntest));
    e_max_N     = zeros(size(Ntest));
    theta_max_N = zeros(size(Ntest));
    e0_N        = zeros(size(Ntest));

    for ii = 1:numel(Ntest)
        N_ii = Ntest(ii);
        e_ii = zeros(size(thetas_conv));
        for k = 1:numel(thetas_conv)
            Gw_t = wingGeometry(wing, N_ii, thetas_conv(k));
            Pw_t = aeroParams(data.AF.SD7062, data.CdSD, wing.inc, fl.V*ones(N_ii, 1));
            ft   = @(a) liftingLineWingOnly(Gw_t, Pw_t, a).CL - CL_req;
            at   = fzero(ft, [deg2rad(-4), deg2rad(12)]);
            ot   = liftingLineWingOnly(Gw_t, Pw_t, at);
            e_ii(k) = ot.e;
        end
        e_curves{ii} = e_ii;

        % Precise optimum of this mesh (bounded search over the swept range) and
        % untwisted value: these feed the convergence table
        Pw_t = aeroParams(data.AF.SD7062, data.CdSD, wing.inc, fl.V*ones(N_ii, 1));
        [th_o, mf] = fminbnd(@(t) -wingAtCL(wing, N_ii, t, Pw_t, CL_req).e, ...
                             min(thetas), max(thetas), optimset('TolX', 1e-5));
        theta_max_N(ii) = th_o;
        e_max_N(ii)     = -mf;
        e0_N(ii)        = wingAtCL(wing, N_ii, 0, Pw_t, CL_req).e;
    end
    e_inf = e_max_N(end);                            % finest mesh as reference
    res.conv = struct('Ntest', Ntest, 'thetas_conv', thetas_conv, 'e_curves', {e_curves}, ...
                      'e_max_N', e_max_N, 'theta_max_N', theta_max_N, 'e0_N', e0_N, 'e_inf', e_inf);
end
end

function [out, alpha_trim] = wingAtCL(wing, N, theta_t, Pw, CL_req)
% WINGATCL  Wing-only lifting line trimmed to CL_req for a given tip twist
%           (same steps as the loop above; used by the refinement).
%   Pw.Q must be [N x 1] or scalar.
Gw_aux = wingGeometry(wing, N, theta_t);
f      = @(a) liftingLineWingOnly(Gw_aux, Pw, a).CL - CL_req;
alpha_trim = fzero(f, [deg2rad(-4), deg2rad(12)]);
out    = liftingLineWingOnly(Gw_aux, Pw, alpha_trim);
end

function v = getOpt(s, name, default)
% GETOPT  Value of the field name of the struct s, or default if it is missing or empty.
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end
