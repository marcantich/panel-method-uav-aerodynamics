function P = aeroParams(af, Cdv, inc, Q)
% AEROPARAMS  Aerodynamic parameters of one lifting surface (wing or tail),
%             packed for liftingLine.
%
% INPUTS
%   af    struct  airfoil data saved by main.m (a0_rad, alphaL0 [deg], Cm_ac, xac)
%   Cdv   handle  viscous polar Cd = f(Cl)
%   inc   double  incidence of the surface w.r.t. the boom [rad] (iw or ih)
%   Q     double  local speed at the control points [m/s]: scalar or [N x 1]
% OUTPUTS
%   P     struct  a0 [1/rad], alphaL0 [rad], Cm_ac, xac, Cdv, inc [rad], Q

P.a0      = af.a0_rad;
P.alphaL0 = deg2rad(af.alphaL0);
P.Cm_ac   = af.Cm_ac;
P.xac     = af.xac;
P.Cdv     = Cdv;
P.inc     = inc;
P.Q       = Q;
end
