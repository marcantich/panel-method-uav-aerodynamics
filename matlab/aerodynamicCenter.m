function S = aerodynamicCenter(aoa, Cl, Cm_LE, Cm_c4, Cn)
% AERODYNAMICCENTER  Least-squares linear fits of an alpha sweep.
%   Cl = a0*(alpha - alphaL0),  Cm_c4 = Cm_c4_0 + dCm_c4*alpha,
%   Cm_LE = Cm_ac - (x_ac/c)*Cn  (aerodynamic center, Cn = normal force)
%
% INPUTS
%   aoa, Cl, Cm_LE, Cm_c4, Cn   [Nx1]  alpha sweep [deg] and the coefficients
% OUTPUTS
%   S   struct  a0_deg, a0_rad, alphaL0 [deg], dCm_c4_deg, dCm_c4_rad, xac, Cm_ac
%               and the fitted polynomials pCl, pCm, pAC
S.pCl = polyfit(aoa, Cl, 1);
S.a0_deg = S.pCl(1);                 % [1/deg]
S.a0_rad = S.pCl(1)*180/pi;          % [1/rad]
S.alphaL0 = -S.pCl(2)/S.pCl(1);      % [deg]

S.pCm = polyfit(aoa, Cm_c4, 1);
S.dCm_c4_deg = S.pCm(1);             % [1/deg]
S.dCm_c4_rad = S.pCm(1)*180/pi;      % [1/rad]

S.pAC = polyfit(Cn, Cm_LE, 1);
S.xac = -S.pAC(1);
S.Cm_ac = S.pAC(2);
end
