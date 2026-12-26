function [A, Vk] = influenceCoefficients(Vij, Vii, c, a0, kinf, isSelf)
% INFLUENCECOEFFICIENTS  Matrix A of the system A*Gamma = b (lecture M1_L2, slide 29).
%   a_ij = -1/2 * Cl_alpha * c_{i+1/2} * (V_ij . k_inf)          i ~= j
%   a_ii = -1/2 * Cl_alpha * c_{i+1/2} * (V_ii . k_inf) + 1      (own horseshoe)
%   i = row = slice whose control point X_{i+1/2} is evaluated (its chord scales the row)
%   j = column = horseshoe j that induces the velocity (unit Gamma_j)
%
% INPUTS
%   Vij     [M x N x 3]  Vij(i,j,:) = velocity at control point i due to horseshoe j
%   Vii     [M x N x 3]  same, computed with the lateral semi-infinite legs only;
%                        only the diagonal Vii(i,i,:) is used (own horseshoe, slide 25)
%   c       [M x 1]      chord at the control points c_{i+1/2}
%   a0      double       Cl_alpha of the airfoil [1/rad]
%   kinf    [1 x 3]      unit vector perpendicular to the freestream
%   isSelf  logical      true when the control points belong to the surface of the horseshoes
% OUTPUTS
%   A       [M x N]      influence matrix
%   Vk      [M x N]      Vij . kinf

M = size(Vij, 1);      % control points (rows)
N = size(Vij, 2);      % horseshoes (columns)
A  = zeros(M, N);
Vk = zeros(M, N);

for i = 1:M
    for j = 1:N
        % V.k_inf: scalar product component by component (x,y,z)
        Vkij = 0;
        for k = 1:3
            if i == j && isSelf
                Vkij = Vkij + Vii(i, i, k)*kinf(k);
            else
                Vkij = Vkij + Vij(i, j, k)*kinf(k);
            end
        end

        Vk(i, j) = Vkij;

        if i == j && isSelf
            A(i, j) = -0.5*a0*c(i)*Vkij + 1;
        else
            A(i, j) = -0.5*a0*c(i)*Vkij;
        end
    end
end
end
