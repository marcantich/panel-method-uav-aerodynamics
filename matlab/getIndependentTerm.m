function b = getIndependentTerm(panel, Qinf)
% GETINDEPENDENTTERM  Right-hand side of the panel system, b_i = -Qinf . t_i.
%
% INPUTS
%   panel   struct  from panelGeometry
%   Qinf    [2x1]   free-stream velocity [Uinf; Winf]
% OUTPUTS
%   b       [Nx1]   independent term
Uinf = Qinf(1);
Winf = Qinf(2);
N = panel.N;
b = zeros(N, 1);
for i = 1:N
    b(i) = -(Uinf*panel.ca(i)-Winf*panel.sa(i));
end
end
