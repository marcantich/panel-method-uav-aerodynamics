function Cl = getLiftdistribution(gamma, Qinf, c, panel)
% GETLIFTDISTRIBUTION  Lift coefficient by Kutta-Joukowski, Cl = 2*sum(gamma*l)/(Q*c).
%
% INPUTS
%   gamma   [Nx1]   vortex strengths
%   Qinf    [2x1]   free-stream velocity [U; W]
%   c       double  chord
%   panel   struct  from panelGeometry
% OUTPUTS
%   Cl      lift coefficient
Qinf_module = sqrt(Qinf(1)^2+Qinf(2)^2);
Cl = 0;
for i = 1:panel.N
    Cl = Cl+2*(gamma(i)*panel.l(i))/(Qinf_module*c);
end
end
