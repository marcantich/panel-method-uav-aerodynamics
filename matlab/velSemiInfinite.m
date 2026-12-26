function V = velSemiInfinite(P, XA, ur)
% VELSEMIINFINITE  Velocity induced by semi-infinite straight vortex lines of unit
%                  strength starting at A and going to infinity in the direction ur
%                  (lecture M1_L2, slide 22).
%
%   V_inf,A = Gamma/(4*pi) * 1/( |rA| + ur.rA ) * ( ur x urA ),   urA = rA/|rA|
%   with rA = P - A and Gamma = 1.
%
% INPUTS
%   P    [M x 3]  points where the velocity is computed
%   XA   [N x 3]  start point A of each semi-infinite line
%   ur   [1 x 3]  unit vector along the vortex line (sense of Gamma on the line).
%                 The sign was fixed with the single-horseshoe downwash test
%                 (see horseshoeInfluence).
% OUTPUTS
%   V    [M x N x 3]  V(i,j,:) = velocity at P_i due to line j (Gamma = 1)

M = size(P, 1);
N = size(XA, 1);
V = zeros(M, N, 3);
for i = 1:M
    for j = 1:N
        rA = P(i, :) - XA(j, :);
        norm_rA = norm(rA);
        ur_rA   = dot(ur, rA);
        urA     = rA/norm_rA;

        V(i, j, :) = 1/(4*pi) * 1 / (norm_rA+ur_rA) * cross(ur, urA);
    end
end
end
