function [Q, s] = slipstreamQ(G, prop, bemt, V, n)
% SLIPSTREAMQ  Local axial velocity at the wing control points with the wakes
%              of the two propellers:
%                   Q(y) = V + f(y) * V_W(n)
%              f = fraction of the slice [y - dy/2, y + dy/2] that lies inside
%              the strip |y -+ bp| <= R of a propeller (width 2R, no wake
%              contraction). f is 1 inside, 0 outside and in between only for
%              the slices cut by the edge of a wake, so that the strip width
%              does not depend on the mesh.
%              Both propellers turn at the same speed and bp > R.
%
% INPUTS
%   G     struct  wing geometry from wingGeometry (G.y, G.dy [N x 1])
%   prop  struct  prop.bp (propellers at y = -bp, +bp [m]), prop.R [m]
%   bemt  table   columns: n [rpm], P [W], T [N], V_W [m/s], Aw/Adisk
%   V     double  free-stream velocity [m/s]
%   n     double  rotational speed of both propellers [rpm], inside the table
%
% OUTPUTS
%   Q     [N x 1]  local velocity at the control points [m/s]
%   s     struct   n, P, T, V_W [1 x 2] (left, right)

% BEMT values at n (pchip: monotone between the table points)
at = @(col) interp1(bemt(:, 1), bemt(:, col), n, 'pchip');
s  = struct('n', [n n], 'P', [1 1]*at(2), 'T', [1 1]*at(3), 'V_W', [1 1]*at(4));

% Slice edges, folded onto the right half-wing (both wakes are symmetric)
yA = abs(G.y) - G.dy/2;
yB = abs(G.y) + G.dy/2;

% Overlap of each slice with the strip [bp-R, bp+R], as a fraction of dy
f = max(min(yB, prop.bp + prop.R) - max(yA, prop.bp - prop.R), 0) ./ G.dy;

Q = V + at(4)*f;
end
