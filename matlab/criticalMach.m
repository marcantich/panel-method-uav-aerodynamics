function Mcr = criticalMach(Cp0_min)
% CRITICALMACH  Critical Mach number: first M at which the Karman-Tsien corrected
%               Cp0_min reaches Cp*(M). Marching search with step dM = 1e-4.
%
% INPUTS
%   Cp0_min   most negative incompressible Cp
% OUTPUTS
%   Mcr       critical Mach number
M = 0.10;
dM = 0.0001;
while karmanTsien(Cp0_min, M) > cpCritical(M) && M < 0.99
    M = M+dM;
end
Mcr = M;
end
