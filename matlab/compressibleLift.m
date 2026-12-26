function Cl = compressibleLift(Cp0, panel, alpha_deg, M, c)
% COMPRESSIBLELIFT  Lift coefficient at Mach M: each panel Cp0 is corrected with
%                   Karman-Tsien and the corrected pressures are integrated again.
%
% INPUTS
%   Cp0        [Nx1]   incompressible Cp
%   panel      struct  from panelGeometry
%   alpha_deg  double  angle of attack [deg]
%   M          double  free-stream Mach number
%   c          double  chord
% OUTPUTS
%   Cl         compressible lift coefficient
Cp = zeros(panel.N, 1);
for i = 1:panel.N
    Cp(i) = karmanTsien(Cp0(i), M);
end
Cl = forceCoefficients(Cp, panel, alpha_deg, c);
end
