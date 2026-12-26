function V = velFiniteSegment(P, XA, XB)
% VELFINITESEGMENT  Velocity induced by finite straight vortex segments of unit
%                   strength, from A to B (lecture M1_L2, slide 21).
%
%   V_AB = Gamma/(4*pi) * (|rA|+|rB|) / ( |rA||rB| (|rA||rB| + rA.rB) ) * (rA x rB)
%   with rA = P - A, rB = P - B  and Gamma = 1.
%
% INPUTS
%   P       [M x 3]  points where the velocity is computed
%   XA, XB  [N x 3]  start and end of each segment
% OUTPUTS
%   V       [M x N x 3]  V(i,j,:) = velocity at P_i due to segment j (Gamma = 1)

M = size(P, 1);
N = size(XA, 1);
V = zeros(M, N, 3);
for i = 1:M
    for j = 1:N
        rA = P(i, :) - XA(j, :);
        rB = P(i, :) - XB(j, :);

        norm_rA = norm(rA);
        norm_rB = norm(rB);
        rA_rB   = dot(rA, rB);

        V(i, j, :) = 1/(4*pi) * (norm_rA+norm_rB) / (norm_rA*norm_rB*(norm_rA*norm_rB+rA_rB)) * cross(rA, rB);
    end
end
end
