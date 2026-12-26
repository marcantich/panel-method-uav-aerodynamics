function res = task3_slipstream(data, theta_t, opts)
% TASK3_SLIPSTREAM  PROCESS of Task 3 (power loop): steady level flight with the
%                   propeller slipstream on the wing. No plots, no prints.
%
% Unknowns (alpha, ih, n):  L = W,  Cm_cg = 0,  2 T(n) = D(alpha, ih, n)
% Fixed-point iteration on the thrust per propeller T:
%   T_0 = D_no_slipstream / 2
%   repeat
%     1) n      such that T_BEMT(n) = T_k
%     2) Q(y)   = V + V_W(n) inside the wakes          (slipstreamQ)
%     3) alpha, ih : trim with this Q                  (trimpoint)
%     4) D      = induced + parasite                   (dragBuild)
%     5) T_{k+1} = D / 2
%   until |D/2 - T_k| < tol
% The horizontal tail keeps Q = V (only the wing is affected by the wakes).
%
% INPUTS
%   data      struct  from setupAircraft
%   theta_t   double  wing tip twist [rad] (Task 1)
%   opts      (optional) struct fields
%               tol       tolerance on |D/2 - T| [N]    (1e-4)
%               maxIter   maximum number of iterations  (30)
% OUTPUTS
%   res   struct
%         alpha, ih [rad], n [rpm], T (per propeller) [N], V_W [m/s],
%         P_prop (per propeller) [W], P_total [W], D (dragBuild struct),
%         Q [Nw x 1], out (liftingLine), trimCoef, Gw, theta_t, stab, check, sweep,
%         base (same state without slipstream: alpha, ih, D, out, trimCoef, stab),
%         hist (k, T, n, alpha, ih, D, resT), converged

if nargin < 3, opts = struct(); end
tol     = getOpt(opts, 'tol',     1e-4);
maxIter = getOpt(opts, 'maxIter', 30);

Gh = data.Gh;   Ph = data.Ph;   bemt = data.bemt;
Gw = wingGeometry(data.wing, data.Nw, theta_t);          % twisted wing

%% ---- Starting point: trim and drag without slipstream ----
[alpha0, ih0, trimCoef0, out0, D0] = trimAndDrag(data.Pw);
T = D0.total / 2;

%% ---- Power loop ----
H = nan(maxIter, 7);
converged = false;
for k = 1:maxIter
    % 1) rotational speed that gives the thrust T
    n = rpmFromThrust(bemt, T);

    % 2) wing velocity with the two wakes
    Pw = data.Pw;
    [Pw.Q, s] = slipstreamQ(Gw, data.prop, bemt, data.fl.V, n);

    % 3) + 4) trim and drag with this Q
    [alpha, ih, trimCoef, out, D] = trimAndDrag(Pw);

    % 5) thrust = drag residual and update
    residual  = D.total/2 - T;

    H(k, :) = [k, T, n, alpha, ih, D.total, residual];
    if abs(residual) < tol
        converged = true;
        break
    end
    T = D.total / 2;
end
H = H(1:k, :);
if ~converged
    warning('task3_slipstream:noConvergence', ...
            'Power loop not converged after %d iterations (|D/2 - T| = %.2e N)', k, abs(residual));
end

%% ---- Check of the final trim with Method 2 (iterative, full model) ----
[alpha_it, ih_it, histIt] = trimIterative(Gw, Gh, Pw, Ph, data.x_cg, data.fl, struct('verbose', false));
check = struct('alpha_it', alpha_it, 'ih_it', ih_it, 'nIter', histIt.nIter, ...
               'y', trimResponse(Gw, Gh, Pw, Ph, alpha, ih, data.x_cg));

%% ---- Static longitudinal stability (same derivatives as Task 2) ----
% Q is frozen at the trim value (fixed rpm): the derivatives are those of a
% perturbation in alpha at constant throttle. The coefficients are referred to
% the free-stream q*Sw*MAC in both cases (Qref = tip speed = V), so the static
% margin SM = -Cm_alpha/CL_alpha of Task 2 and Task 3 are directly comparable.
stab  = stabDerivs(data.Pw, alpha0, ih0, trimCoef0);
stabS = stabDerivs(Pw,      alpha,  ih,  trimCoef);

%% ---- Cm_cg(alpha) with the full model at each trim ih (stability plot) ----
aSw = deg2rad(linspace(-4, 12, 17));
CmS = zeros(2, numel(aSw));   CLS = zeros(2, numel(aSw));
for j = 1:numel(aSw)
    y0 = trimResponse(Gw, Gh, data.Pw, Ph, aSw(j), ih0, data.x_cg);
    y1 = trimResponse(Gw, Gh, Pw,      Ph, aSw(j), ih,  data.x_cg);
    CLS(:, j) = [y0(1); y1(1)];   CmS(:, j) = [y0(2); y1(2)];
end
sweep = struct('alpha', aSw, 'CL', CLS, 'Cm', CmS);

res = struct('alpha', alpha, 'ih', ih, 'n', n, 'T', T, 'V_W', s.V_W(1), ...
             'P_prop', s.P(1), 'P_total', sum(s.P), 'D', D, 'Q', Pw.Q, 'out', out, ...
             'trimCoef', trimCoef, 'Gw', Gw, 'theta_t', theta_t, ...
             'stab', stabS, 'check', check, 'sweep', sweep, ...
             'base', struct('alpha', alpha0, 'ih', ih0, 'D', D0, 'out', out0, ...
                           'trimCoef', trimCoef0, 'stab', stab), ...
             'hist', struct('k', H(:, 1), 'T', H(:, 2), 'n', H(:, 3), 'alpha', H(:, 4), ...
                           'ih', H(:, 5), 'D', H(:, 6), 'resT', H(:, 7)), ...
             'converged', converged);

% TRIMANDDRAG  Trim (alpha, ih) and drag for given wing parameters.
function [a, i_h, coef, o, Dr] = trimAndDrag(P_w)
    [a, i_h, coef] = trimpoint(Gw, Gh, P_w, Ph, [], data.x_cg, data.fl, data.prop);
    P_h = Ph;   P_h.inc = i_h;
    o  = liftingLine(Gw, Gh, P_w, P_h, a);
    Dr = dragBuild(data, o);
end

% STABDERIVS  Stability derivatives at a trim point. Global values from the linear laws of trimpoint (as in Task 2) and a
% breakdown by surface with the same forward step (1 deg) at the trim point,
% so that wing + tail contributions add up to Cm_alpha.
function st = stabDerivs(P_w, a, i_h, coef)
    P_h = Ph;   P_h.inc = i_h;   da = deg2rad(1);
    op = liftingLine(Gw, Gh, P_w, P_h, a + da);
    om = liftingLine(Gw, Gh, P_w, P_h, a);
    xh   = Gh.X(1, 1);   c = Gw.MAC;   xcg = data.x_cg;
    CLw_a = (op.w.CL - om.w.CL) / da;
    CLh_a = ((op.CL - op.w.CL) - (om.CL - om.w.CL)) / da;   % tail, ref. Sw
    eps_a = (op.eps - om.eps) / da;
    st = struct('CL_a', coef.a1, 'Cm_a', coef.b1, 'SM', -coef.b1/coef.a1, ...
                'CLw_a', CLw_a, 'CLh_a', CLh_a, 'eps_a', eps_a, ...
                'Cmw_a', CLw_a*xcg/c, 'Cmh_a', -CLh_a*(xh - xcg)/c);
    st.x_np = xcg + st.SM*c;                 % neutral point behind wing c/4 [m]
end

end

function n = rpmFromThrust(bemt, T)
% RPMFROMTHRUST  Rotational speed n [rpm] that gives the thrust T [N] per propeller:
%                inverse of the same pchip law T(n) used in slipstreamQ.
if T < bemt(1, 3) || T > bemt(end, 3)
    error('task3_slipstream:thrustRange', ...
          'Thrust %.2f N outside the BEMT table (%.2f-%.2f N).', T, bemt(1, 3), bemt(end, 3));
end

% T(n) is a continuous (pchip) function of the table; fzero finds the n that matches T.
n = fzero(@(x) interp1(bemt(:, 1), bemt(:, 3), x, 'pchip') - T, [bemt(1, 1), bemt(end, 1)]);
end

function v = getOpt(s, name, default)
% GETOPT  Value of the field name of the struct s, or default if it is missing or empty.
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end
