function [alphaTrim, ihTrim, coef] = trimpoint(Gw, Gh, Pw, Ph, ~, x_cg, fl, ~)
% TRIMPOINT  Trim of the aircraft: finds the wing angle of attack alpha and the
%            horizontal-tail incidence ih such that
%               1) lift balances weight:    CL = W/(q*Sw)
%               2) pitching moment is zero: Cm_cg = 0
%            It works with or without slipstream (the slipstream enters through Pw.Q).
%
% Both CL and Cm_cg are LINEAR in (alpha, ih) in the lifting-line model:
%       CL = CL0 + a1*alpha + a2*ih
%       Cm = Cm0 + b1*alpha + b2*ih
% so 3 calls to liftingLine per pass give the 6 coefficients, and a 2x2 linear
% system gives the solution (no search needed). The linearization is repeated
% around the solution (Newton, up to 4 passes) because CL and Cm are not exactly
% linear in alpha.
%
% INPUTS
%   Gw, Gh, Pw, Ph   as in liftingLine (Ph.inc is overwritten with ih)
%   x_cg             c.g. position behind the wing c/4 [m] (positive aft)
%   fl               flight condition (fl.W, fl.q)
%   (the 5th and 8th arguments are not used)
% OUTPUTS
%   alphaTrim, ihTrim   [rad]   (alpha: wing chord; ih: w.r.t. the boom)
%   coef   struct with the linear laws (angles in rad):
%          CL = CL0 + a1*alpha + a2*ih,   Cm = Cm0 + b1*alpha + b2*ih
%          fields CL0, a1, a2, Cm0, b1, b2, nNewton, CL_req, alphaTrim, ihTrim and
%          handles coef.CL(alpha, ih), coef.Cm(alpha, ih)

CL_req = fl.W / (Gw.S * fl.q);
target = [CL_req; 0];                  % desired [CL; Cm_cg]

% The linearization is repeated around the latest solution (Newton steps):
% pass 1 linearises at (0,0); the next passes re-linearise at the trim point,
% which removes the error of extrapolating the alpha-sensitivity from alpha = 0
% (the wake alignment makes CL, Cm slightly non-linear in alpha).
d       = deg2rad(1);                  % perturbation [rad]
x       = [0; 0];                      % [alpha; ih] linearization point
nNewton = 4;   tolStep = 1e-7;         % max passes, convergence on the step [rad]
for it = 1:nNewton
    % ---- 3 evaluations: base point and one small perturbation per unknown ----
    y0 = trimResponse(Gw, Gh, Pw, Ph, x(1),   x(2),   x_cg);
    ya = trimResponse(Gw, Gh, Pw, Ph, x(1)+d, x(2),   x_cg);   % only alpha changed
    yi = trimResponse(Gw, Gh, Pw, Ph, x(1),   x(2)+d, x_cg);   % only ih changed

    % ---- sensitivities (columns: effect of alpha, effect of ih) ----
    J = [(ya - y0), (yi - y0)] / d;    % 2x2: [a1 a2; b1 b2]

    % ---- Newton step: J*dx = target - y(x) ----
    dx = J \ (target - y0);
    x  = x + dx;
    if norm(dx) < tolStep, break, end
end
alphaTrim = x(1);
ihTrim    = x(2);

% ---- coefficients of the linear laws (tangent at the trim point), for plotting ----
%   CL(alpha,ih) = CL0 + a1*alpha + a2*ih      (alpha, ih in rad)
%   Cm(alpha,ih) = Cm0 + b1*alpha + b2*ih
% CL0, Cm0 are the intercepts at alpha = ih = 0 of the tangent plane at the last
% linearization point (so the laws stay valid in absolute angles).
xl = x - dx;                           % point where J was computed
c0 = y0 - J*xl;
coef = struct('CL0', c0(1), 'a1', J(1, 1), 'a2', J(1, 2), ...
              'Cm0', c0(2), 'b1', J(2, 1), 'b2', J(2, 2), 'nNewton', it, ...
              'CL_req', CL_req, 'alphaTrim', alphaTrim, 'ihTrim', ihTrim);
coef.CL = @(alpha, ih) coef.CL0 + coef.a1*alpha + coef.a2*ih;
coef.Cm = @(alpha, ih) coef.Cm0 + coef.b1*alpha + coef.b2*ih;
end
