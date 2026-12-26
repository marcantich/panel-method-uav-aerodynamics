function V = horseshoeInfluence(P, XA, XB, iinf)
% HORSESHOEINFLUENCE  Velocity induced at points P by unit-strength vortex horseshoes
%                     (lecture M1_L2, slides 20-22), vectorized.
%   Each horseshoe j is a semi-infinite vortex coming from infinity to A_j, a finite
%   vortex A_j -> B_j and a semi-infinite vortex from B_j to infinity. The two
%   semi-infinite legs are parallel to iinf (aligned with the freestream, so the
%   result depends on alpha):   V = V_inf,A + V_AB - V_inf,B
%
% INPUTS
%   P       [M x 3]  points where the velocity is evaluated
%                    (wing: control points X_{i+1/2}; tail: points of the stabilizer)
%   XA, XB  [N x 3]  ends A_j = X_j and B_j = X_{j+1} of each horseshoe
%   iinf    [1 x 3]  unit vector of the freestream, [cos(alpha) 0 sin(alpha)]
% OUTPUTS
%   V       [M x N x 3]  V(i,j,:) = velocity at P_i due to horseshoe j with Gamma_j = 1 [1/m].
%                        For a given Gamma [N x 1]:  Vind(i,:) = sum_j V(i,j,:) * Gamma_j

%% ---- finite vortex A->B ----
V_AB = velFiniteSegment(P, XA, XB);

%% ---- semi-infinite vortices ----
ur = -iinf;
V_infA = velSemiInfinite(P, XA, ur);
V_infB = velSemiInfinite(P, XB, ur);

%% ---- assemble ----
V = V_infA + V_AB - V_infB;

end
