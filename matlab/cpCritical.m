function Cps = cpCritical(M)
% CPCRITICAL  Pressure coefficient at a sonic point (isentropic flow, gamma = 1.4).
%
% INPUTS
%   M     free-stream Mach number
% OUTPUTS
%   Cps   critical pressure coefficient Cp*
g = 1.4;
Cps = 2/(g*M^2)*(((2+(g-1)*M^2)/(g+1))^(g/(g-1))-1);
end
