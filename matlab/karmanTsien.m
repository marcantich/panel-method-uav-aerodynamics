function Cp = karmanTsien(Cp0, M)
% KARMANTSIEN  Karman-Tsien compressibility correction of one Cp.
%
% INPUTS
%   Cp0   incompressible Cp
%   M     free-stream Mach number
% OUTPUTS
%   Cp    compressible Cp
beta = sqrt(1-M^2);
Cp = Cp0/(beta+(Cp0/2)*M^2/(1+beta));
end
