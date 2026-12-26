function G = placeSurface(G, lh, lv, iw)
% PLACESURFACE  Moves a surface built by wingGeometry (c/4 line at x = z = 0) to its
%               position in WING axes (x backwards, z up, origin at the wing c/4).
%
% INPUTS
%   G        struct  from wingGeometry
%   lh, lv   double  c/4 position of the surface w.r.t. the wing c/4, in BOOM axes [m]
%   iw       double  wing incidence w.r.t. the boom [rad] (boom -> wing axes rotation)
% OUTPUTS
%   G        struct  the input with X and Xm displaced

xo =  lh*cos(iw) + lv*sin(iw);
zo = -lh*sin(iw) + lv*cos(iw);
G.X  = G.X  + [xo 0 zo];
G.Xm = G.Xm + [xo 0 zo];
end
