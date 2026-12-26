function [Cm_LE, Cm_c4, xcp] = getMomentdistribution(Cp, Cz, c, panel)
% GETMOMENTDISTRIBUTION  Pitching moments (nose-up positive) and center of pressure.
%
% INPUTS
%   Cp      [Nx1]   pressure coefficient
%   Cz      double  normal force coefficient Cn
%   c       double  chord
%   panel   struct  from panelGeometry
% OUTPUTS
%   Cm_LE   moment coefficient about the leading edge
%   Cm_c4   moment coefficient about c/4
%   xcp     center of pressure x_cp/c (NaN if Cn ~ 0)
dx = diff(panel.x);
dz = diff(panel.z);

Cm_LE = sum(Cp.*(panel.xc.*dx+panel.zc.*dz))/c^2;
Cm_c4 = Cm_LE+0.25*Cz;                             % moment transfer LE -> c/4

if abs(Cz) < 1e-6
    xcp = NaN;
else
    xcp = -Cm_LE/Cz;                               % point where Cm = 0
end
end
