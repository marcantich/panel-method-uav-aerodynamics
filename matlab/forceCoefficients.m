function [Cl, Cd, Cz, Cx] = forceCoefficients(Cp, panel, alpha_deg, c)
% FORCECOEFFICIENTS  Force coefficients by integration of any Cp distribution
%                    (incompressible or compressibility-corrected),
%                    F = -(1/c) sum(Cp*l*n).
%
% INPUTS
%   Cp         [Nx1]   pressure coefficient
%   panel      struct  from panelGeometry
%   alpha_deg  double  angle of attack [deg]
%   c          double  chord
% OUTPUTS
%   Cl, Cd     lift and drag coefficients (wind axes)
%   Cz, Cx     force coefficients in airfoil axes (Cz = Cn)
alpha = deg2rad(alpha_deg);

Cx = -1/c*sum(Cp.*panel.l.*panel.sa);              % n_x = sa
Cz = -1/c*sum(Cp.*panel.l.*panel.ca);              % n_z = ca

% Projection on k_inf = (-sin a, cos a) and i_inf = (cos a, sin a)
Cl = -Cx*sin(alpha)+Cz*cos(alpha);
Cd = Cx*cos(alpha)+Cz*sin(alpha);
end
