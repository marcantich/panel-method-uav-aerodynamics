function [Cp, Cl, Cd, Cx, Cz] = getPressuredistribution(gamma, Qinf, c, panel)
% GETPRESSUREDISTRIBUTION  Cp at the control points and force coefficients.
%
% INPUTS
%   gamma   [Nx1]   vortex strengths
%   Qinf    [2x1]   free-stream velocity [U; W]
%   c       double  chord
%   panel   struct  from panelGeometry
% OUTPUTS
%   Cp       [Nx1]  pressure coefficient
%   Cl, Cd   lift and drag coefficients (wind axes)
%   Cx, Cz   force coefficients in airfoil axes (Cz = Cn)
alpha_deg = atan2d(Qinf(2), Qinf(1));
Qinf_module = sqrt(Qinf(1)^2+Qinf(2)^2);

Cp = 1-(gamma/Qinf_module).^2;                     % |V_ext| = |gamma|
[Cl, Cd, Cz, Cx] = forceCoefficients(Cp, panel, alpha_deg, c);
end
