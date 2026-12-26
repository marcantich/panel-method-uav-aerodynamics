function [a, b, Nel] = applyKutta(a, b, N, Nel)
% APPLYKUTTA  Imposes the Kutta condition gamma_1 + gamma_N = 0 by replacing
%             the equation of one lower-surface panel.
%
% INPUTS
%   a, b   system matrix and right-hand side
%   N      number of panels
%   Nel    (optional) row to replace, default round(N/4) (middle of the lower surface)
% OUTPUTS
%   a, b   modified system
%   Nel    row that was replaced
if nargin < 4 || isempty(Nel)
    Nel = round(N/4);
end
a(Nel, :) = 0;
a(Nel, 1) = 1;
a(Nel, N) = 1;
b(Nel) = 0;
end
