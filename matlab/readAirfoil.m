function [x, z] = readAirfoil(file)
% READAIRFOIL  Reads the node coordinates of an airfoil.
%
% INPUTS
%   file   txt file with columns [index x z], N+1 nodes ordered
%          TE -> lower surface -> LE -> upper surface -> TE
% OUTPUTS
%   x, z   [(N+1)x1]  node coordinates
data = load(file);
x = data(:, 2);
z = data(:, 3);
end
