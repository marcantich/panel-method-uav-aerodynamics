function [alphaTrim, ihTrim, hist] = trimIterative(Gw, Gh, Pw, Ph, x_cg, fl, opts)
% TRIMITERATIVE  Trim by block (Gauss-Seidel) iteration on the FULL non-linear
%                lifting-line model (no linearization):
%
%   ih_0 = 0
%   repeat
%     1) alpha_k : CL(alpha, ih_{k-1}) = CL_req     (fzero in alpha, ih fixed)
%     2) ih_k    : Cm_cg(alpha_k, ih)  = 0          (fzero in ih, alpha fixed)
%   until |d alpha|/|alpha| < tol  and  |d ih|/|ih| < tol
%         and the residuals of CL and Cm are small.
%
% Near the solution the error is multiplied each iteration by
%       rho = (a2*b1)/(a1*b2)     (coefficients of the linear laws, see trimpoint)
% so the loop converges if |rho| < 1.
%
% INPUTS
%   Gw, Gh, Pw, Ph, x_cg, fl   as in trimpoint
%   opts   (optional) struct fields
%            tol       relative tolerance on alpha and ih between iterations [-] (1e-4)
%            tolAbs    absolute tolerance used when |ih| or |alpha| ~ 0 [rad]    (1e-6)
%            tolCm     residual tolerance on Cm_cg [-]                           (1e-5)
%            maxIter   maximum number of outer iterations                        (50)
%            ih0       initial tail incidence [rad]                              (0)
%            verbose   print each iteration                                      (true)
% OUTPUTS
%   alphaTrim, ihTrim   [rad]
%   hist   struct with the iteration history (k, alpha, ih, CL, Cm, dAlphaRel,
%          dIhRel, nEval), CL_req, the convergence flag and nIter

if nargin < 7, opts = struct(); end
tol     = getOpt(opts, 'tol',     1e-4);
tolAbs  = getOpt(opts, 'tolAbs',  1e-6);
tolCm   = getOpt(opts, 'tolCm',   1e-5);
maxIter = getOpt(opts, 'maxIter', 50);
ih      = getOpt(opts, 'ih0',     0);
verbose = getOpt(opts, 'verbose', true);

CL_req = fl.W / (Gw.S * fl.q);
fzOpt  = optimset('TolX', 1e-7, 'Display', 'off');   % 1e-7 rad ~ 6e-6 deg: far below the 1% target

% Scalar residual functions (each call = one liftingLine solve)
nEval = 0;
    function r = resCL(a, i_h)
        y = trimResponse(Gw, Gh, Pw, Ph, a, i_h, x_cg);  nEval = nEval + 1;
        r = y(1) - CL_req;
    end
    function r = resCm(a, i_h)
        y = trimResponse(Gw, Gh, Pw, Ph, a, i_h, x_cg);  nEval = nEval + 1;
        r = y(2);
    end

alpha = deg2rad(3);                        % only the initial guess for fzero
H = nan(maxIter, 8);
converged = false;

if verbose
    fprintf('\n--- Iterative trim (fzero, Gauss-Seidel) ---\n');
    fprintf('  k   alpha[deg]    ih[deg]      CL        Cm_cg      |da|/a     |dih|/ih\n');
end

for k = 1:maxIter
    alphaOld = alpha;   ihOld = ih;

    % 1) Lift loop: alpha such that CL = CL_req with the current ih
    alpha = fzero(@(a) resCL(a, ih), alpha, fzOpt);

    % 2) Moment loop: ih such that Cm_cg = 0 with the new alpha
    ih = fzero(@(i_h) resCm(alpha, i_h), ih, fzOpt);

    % Convergence measures (relative; absolute when the value is ~0)
    dA = abs(alpha - alphaOld) / max(abs(alpha), tolAbs);
    dI = abs(ih    - ihOld)    / max(abs(ih),    tolAbs);

    y = trimResponse(Gw, Gh, Pw, Ph, alpha, ih, x_cg);  nEval = nEval + 1;
    H(k, :) = [k, alpha, ih, y(1), y(2), dA, dI, nEval];

    if verbose
        fprintf('%3d  %10.5f  %10.5f  %9.6f  %+10.2e  %9.2e  %9.2e\n', ...
                k, rad2deg(alpha), rad2deg(ih), y(1), y(2), dA, dI);
    end

    resOK = abs(y(1) - CL_req)/CL_req < tol && abs(y(2)) < tolCm;
    if k > 1 && dA < tol && dI < tol && resOK
        converged = true;
        break
    end
end

H = H(1:k, :);
if ~converged
    warning('trimIterative:noConvergence', ...
            'Not converged after %d iterations (|da|/a = %.2e, |dih|/ih = %.2e)', k, dA, dI);
end

alphaTrim = alpha;   ihTrim = ih;
hist = struct('k', H(:, 1), 'alpha', H(:, 2), 'ih', H(:, 3), 'CL', H(:, 4), 'Cm', H(:, 5), ...
              'dAlphaRel', H(:, 6), 'dIhRel', H(:, 7), 'nEval', H(:, 8), ...
              'CL_req', CL_req, 'converged', converged, 'nIter', k);
end

function v = getOpt(s, name, default)
% GETOPT  Value of the field name of the struct s, or default if it is missing or empty.
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end
