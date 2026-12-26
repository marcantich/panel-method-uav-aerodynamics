function [Vij, Vii] = solveVelocity(Pm, XA, XB, iinf, isSelf)
% SOLVEVELOCITY  Influence velocities Vij (and Vii) of unit horseshoes, for the
%                wing, the horizontal stabilizer and the cross terms.
%   Shared by liftingLine and liftingLineWingOnly.
%
% INPUTS
%   Pm      [M x 3]  control points where the velocity is evaluated
%   XA, XB  [N x 3]  ends A_j, B_j of each horseshoe
%   iinf    [1 x 3]  unit vector of the freestream
%   isSelf  logical  true when Pm are the control points of the same surface
%                    (own horseshoes: the diagonal uses the lateral legs only);
%                    false for cross terms (then Vii = [])
% OUTPUTS
%   Vij     [M x N x 3]  velocity at point i due to horseshoe j (Gamma = 1)
%   Vii     [M x N x 3]  lateral semi-infinite legs only (only the diagonal is used)

ur = -iinf;
N  = size(Pm, 1);

Vij = horseshoeInfluence(Pm, XA, XB, iinf);        % all pairs, bound vortex included
if isSelf
    % Own horseshoe: only the lateral semi-infinite legs (finite segment is 0/0 here)
    Vii = velSemiInfinite(Pm, XA, ur) - velSemiInfinite(Pm, XB, ur);
    for i = 1:N
        Vij(i, i, :) = Vii(i, i, :);
    end
else
    Vii = [];
end
end
