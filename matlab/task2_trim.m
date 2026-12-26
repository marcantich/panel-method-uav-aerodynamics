function res = task2_trim(data, theta_t, opts)
% TASK2_TRIM  PROCESS of Task 2: trim (alpha, ih) without slipstream, with the
%             twisted wing of Task 1. No plots, no prints.
%
% Unknowns (alpha, ih): lift = weight and Cm_cg = 0. Solved with two methods:
%   (1) trimpoint      linearized 2x2 system (Newton re-linearization)
%   (2) trimIterative  Gauss-Seidel + fzero on the full non-linear model
% and compared. Also computes the stability derivative and the CL/Cm sweeps.
%
% INPUTS
%   data     struct from setupAircraft
%   theta_t  wing tip twist [rad] (design twist of Task 1, see main_Part2)
%   opts     (optional) struct fields
%               alpha_plot   alpha sweep [deg]   (linspace(-1,7,17))
%               ih_plot      ih sweep [deg]      ([0 1 2 4 5]); the trim ih is
%                            always added to this list
% OUTPUTS
%   res   struct with
%   Gw (twisted wing), theta_t, alpha_lin, ih_lin, trimCoef, alpha_it, ih_it, hist,
%   errA_rel, errI_rel, y_lin ([CL;Cm] of the linear solution in the full model),
%   rho_th, rho_obs, SM, Cm_alpha, isStable, out (liftingLine at the trim point),
%   sweep (alpha_plot, ih_plot, CL [nIh x nAlpha], Cm [nIh x nAlpha]).

if nargin < 3, opts = struct(); end
alpha_plot = getOpt(opts, 'alpha_plot', linspace(-1, 7, 17));     % [deg]
ih_plot    = getOpt(opts, 'ih_plot',    [0 1 2 4 5]);             % [deg]

Gh = data.Gh;   Pw = data.Pw;   Ph = data.Ph;   x_cg = data.x_cg;   fl = data.fl;
Gw = wingGeometry(data.wing, data.Nw, theta_t);                  % twisted wing

%% ---- Method 1: linear (2x2) trim ----
[alpha_lin, ih_lin, trimCoef] = trimpoint(Gw, Gh, Pw, Ph, [], x_cg, fl, data.prop);   % [rad]

%% ---- Method 2: iterative trim (full non-linear model) ----
[alpha_it, ih_it, hist] = trimIterative(Gw, Gh, Pw, Ph, x_cg, fl, struct('verbose', false));

errA_rel = abs(alpha_it - alpha_lin) / abs(alpha_it);
errI_rel = abs(ih_it    - ih_lin)    / max(abs(ih_it), eps);

% Residuals of the LINEAR solution evaluated with the full model
y_lin = trimResponse(Gw, Gh, Pw, Ph, alpha_lin, ih_lin, x_cg);

% Convergence factor: theory rho = (a2*b1)/(a1*b2) vs observed ratio of steps
rho_th = (trimCoef.a2*trimCoef.b1) / (trimCoef.a1*trimCoef.b2);
dAlpha = diff(hist.alpha);
k_ok   = find(abs(dAlpha(1:end-1)) > 1e-9, 1, 'last');   % avoid round-off ratios
if ~isempty(k_ok), rho_obs = dAlpha(k_ok+1) / dAlpha(k_ok); else, rho_obs = NaN; end

% Static stability (trim is Cm = 0; stability is dCm/dalpha < 0)
SM       = -trimCoef.b1 / trimCoef.a1;                   % static margin [-] (fraction of MAC)
isStable = trimCoef.b1 < 0;

% Coupled wing + tail solution at the trim point
Ph_t = Ph;   Ph_t.inc = ih_lin;
out  = liftingLine(Gw, Gh, Pw, Ph_t, alpha_lin);

%% ---- Sweeps in alpha for several ih (liftingLine reads Ph.inc) ----
ih_plot = sort([ih_plot, rad2deg(ih_lin)]);              % include the trim curve
nI = numel(ih_plot);   nA = numel(alpha_plot);
CLs = zeros(nI, nA);
Ph_s = Ph;                                               % local copy: Ph is not modified
for i = 1:nI
    Ph_s.inc = deg2rad(ih_plot(i));
    for j = 1:nA
        CLs(i, j) = liftingLine(Gw, Gh, Pw, Ph_s, deg2rad(alpha_plot(j))).CL;
    end
end
% Cm_cg from the linear law of trimpoint (tangent at the trim point)
Cms = zeros(nI, nA);
for i = 1:nI
    Cms(i, :) = trimCoef.Cm(deg2rad(alpha_plot), deg2rad(ih_plot(i)));
end

res = struct('Gw', Gw, 'theta_t', theta_t, ...
             'alpha_lin', alpha_lin, 'ih_lin', ih_lin, 'trimCoef', trimCoef, ...
             'alpha_it', alpha_it, 'ih_it', ih_it, 'hist', hist, ...
             'errA_rel', errA_rel, 'errI_rel', errI_rel, 'y_lin', y_lin, ...
             'rho_th', rho_th, 'rho_obs', rho_obs, ...
             'SM', SM, 'Cm_alpha', trimCoef.b1, 'isStable', isStable, 'out', out, ...
             'sweep', struct('alpha_plot', alpha_plot, 'ih_plot', ih_plot, ...
                            'CL', CLs, 'Cm', Cms));
end

function v = getOpt(s, name, default)
% GETOPT  Value of the field name of the struct s, or default if it is missing or empty.
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end
