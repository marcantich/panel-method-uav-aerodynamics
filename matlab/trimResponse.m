function y = trimResponse(Gw, Gh, Pw, Ph, alpha, ih, x_cg)
% TRIMRESPONSE  CL and Cm_cg of the aircraft for given alpha and ih.
%               Shared by trimpoint (linear method) and trimIterative (iterative method).
%
% INPUTS
%   Gw, Gh, Pw, Ph   as in liftingLine (Ph.inc is overwritten with ih)
%   alpha, ih        wing angle of attack and tail incidence [rad]
%   x_cg             c.g. position behind the wing c/4 [m]
% OUTPUTS
%   y   [CL; Cm_cg]  coefficients referred to q*Sw (force) and q*Sw*MAC_w (moment)

Ph.inc = ih;                           % tail incidence is the 2nd unknown
out = liftingLine(Gw, Gh, Pw, Ph, alpha);

Lw = out.w.CL;                         % wing lift
Lh = out.CL - out.w.CL;                % tail lift (already scaled to q*Sw)

% Moment arms. Wing c/4 is at x = 0; x positive backwards (wing axes).
x_w = 0;
x_h = Gh.X(1, 1);                       % x of the tail MAC aerodynamic center (c/4).
                                       % The c/4 line is straight (no sweep), so every
                                       % section, and therefore the MAC, sits at this x.

% Nose-up positive. A lift force behind the c.g. gives a nose-down moment.
% NOTE: out.w.Cm_c4 is only needed for Task 3 (slipstream); with uniform Q
% (Task 2) it is equal to Pw.Cm_ac.
Cm = out.w.Cm_c4 + (Lw*(x_cg - x_w) - Lh*(x_h - x_cg) ) / Gw.MAC;

y = [out.CL; Cm];
end
