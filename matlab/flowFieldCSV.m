function [U, W, Cp, inside] = flowFieldCSV(panel, gamma, alpha_deg, X, Z)
% FLOWFIELDCSV  Velocity and pressure field around the airfoil from the solved
%               constant-strength vortex panel distribution.
%
%   V(P) = Q_inf + sum_j gamma_j * v_j(P)
%
% where v_j(P) is the velocity induced at P by panel j with unit strength. The
% expression of v_j is the one used in getInfluenceCoefficient (local panel
% axes, then rotated to global axes), but evaluated at arbitrary field points
% instead of the control points. Velocities are normalised with |Q_inf|.
%
% INPUTS
%   panel      struct   from panelGeometry
%   gamma      [Nx1]    panel strengths (solveCSV, R.gamma), for |Q_inf| = 1
%   alpha_deg  double   angle of attack [deg]
%   X, Z       arrays   field points (any shape, e.g. from meshgrid)
% OUTPUTS
%   U, W       arrays   velocity components u/Q_inf, w/Q_inf (NaN inside the body)
%   Cp         array    pressure coefficient 1 - |V|^2/Q_inf^2 (incompressible)
%   inside     logical  points inside the airfoil contour

sz = size(X);
xp = X(:);  zp = Z(:);
M  = numel(xp);
u  = cosd(alpha_deg)*ones(M, 1);
w  = sind(alpha_deg)*ones(M, 1);

xj  = panel.x(1:end-1).';   zj  = panel.z(1:end-1).';   % 1xN panel start nodes
xj1 = panel.x(2:end).';     zj1 = panel.z(2:end).';     % 1xN panel end nodes
ca  = panel.ca.';           sa  = panel.sa.';
l   = panel.l.';
g   = gamma(:);

chunk = 4000;                                % limits memory to chunk x N arrays
for k0 = 1:chunk:M
    k  = k0:min(k0+chunk-1, M);
    dx = xp(k) - xj;   dz = zp(k) - zj;      % implicit expansion -> |k| x N
    xl = dx.*ca - dz.*sa;                    % field point in panel-local axes
    zl = dx.*sa + dz.*ca;
    r1 = dx.^2 + dz.^2;
    r2 = (xp(k) - xj1).^2 + (zp(k) - zj1).^2;
    uL = (atan2(zl, xl - l) - atan2(zl, xl))/(2*pi);
    wL = log(r2./r1)/(4*pi);
    u(k) = u(k) + ( uL.*ca + wL.*sa)*g;
    w(k) = w(k) + (-uL.*sa + wL.*ca)*g;
end

inside = reshape(inpolygon(xp, zp, panel.x, panel.z), sz);
U  = reshape(u, sz);   W = reshape(w, sz);
U(inside) = NaN;       W(inside) = NaN;
Cp = 1 - (U.^2 + W.^2);
end
