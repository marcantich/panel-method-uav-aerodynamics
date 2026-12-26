function panel = panelGeometry(x, z)
% PANELGEOMETRY  Panel discretization of the airfoil contour.
%
% INPUTS
%   x, z    [(N+1)x1]  node coordinates (from readAirfoil)
% OUTPUTS
%   panel   struct with N, nodes (x, z), length l, control points (xc, zc) at the
%           panel midpoints, ca = cos(alpha_j), sa = sin(alpha_j).
%           Outward normal n_j = (sa, ca), tangent t_j = (ca, -sa).

panel.N = size(x, 1)-1;

l = zeros(panel.N, 1);
xc = zeros(panel.N, 1);
zc = zeros(panel.N, 1);
ca = zeros(panel.N, 1);
sa = zeros(panel.N, 1);

for i = 1:panel.N
    l(i) = sqrt((x(i+1)-x(i))^2+(z(i+1)-z(i))^2);
    xc(i) = (x(i+1)+x(i))/2;
    zc(i) = (z(i+1)+z(i))/2;
    ca(i) = (x(i+1)-x(i))/l(i);
    sa(i) = (z(i)-z(i+1))/l(i);      % index order gives an outward normal
end

panel.l = l;
panel.xc = xc;
panel.zc = zc;
panel.x = x;
panel.z = z;
panel.ca = ca;
panel.sa = sa;

end
