function Vext = getSpeeddistribution(gamma, panel)
% GETSPEEDDISTRIBUTION  Outer surface velocity at the control points, V = gamma*t.
%
% INPUTS
%   gamma   [Nx1]   vortex strengths
%   panel   struct  from panelGeometry
% OUTPUTS
%   Vext    [Nx2]   velocity (u, w) in airfoil axes
Vext = zeros(panel.N, 2);
for i = 1:panel.N
    Vext(i, :) = gamma(i)*[panel.ca(i), -panel.sa(i)];
end
end
