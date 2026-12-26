function out = liftingLineWingOnly(Gw, Pw, alpha)
% LIFTINGLINEWINGONLY  Prandtl lifting line (horseshoe vortices) for the wing alone,
%                      with no tail (used for the twist study, Task 1).
%                      Same model as liftingLine with the tail blocks removed.
%
% INPUTS
%   Gw     struct  wing geometry from wingGeometry (X, Xm, dy, c, theta, S, AR, N)
%   Pw     struct  aerodynamic parameters from aeroParams (a0, alphaL0, Cdv, Q)
%   alpha  double  angle of attack of the wing chord [rad]
% OUTPUTS
%   out    struct  CL, CDi, CDv   wing coefficients (reference Qref^2*Sw)
%                  e              Oswald efficiency CL^2/(pi*AR*CDi)
%                  cl, y, Gamma   spanwise c_l, control-point y [m] and circulation

Nw = Gw.N;
a0w = Pw.a0;  Cl0w = -a0w*Pw.alphaL0;
Qw  = expandQ(Pw.Q, Nw);
Qref = Qw(1);

iinf = [cos(alpha), 0, sin(alpha)];
kinf = [-sin(alpha), 0, cos(alpha)];

XAw = Gw.X(1:end-1, :);
XBw = Gw.X(2:end, :);

[Vww, Viiw] = solveVelocity(Gw.Xm, XAw, XBw, iinf, true);
[Aww, Vkww] = influenceCoefficients(Vww, Viiw, Gw.c, a0w, kinf, true);

rhsw = 0.5*Gw.c.*Qw.*(Cl0w + a0w*(alpha + Gw.theta));
Gam  = Aww\rhsw;

aiw = (Vkww*Gam)./Qw;
Clw = 2*Gam./(Gw.c.*Qw);

CLw  =  2*sum(Qw.*Gam.*Gw.dy) / (Qref^2*Gw.S);
CDiw = -2*sum(Qw.*Gam.*Gw.dy.*aiw) / (Qref^2*Gw.S);
CDvw =  sum(Pw.Cdv(Clw).*Qw.^2.*Gw.c.*Gw.dy) / (Qref^2*Gw.S);

out.CL = CLw;  out.CDi = CDiw;  out.CDv = CDvw;
out.e  = CLw^2/(pi*Gw.AR*CDiw);
out.cl = Clw;  out.y = Gw.y;  out.Gamma = Gam;
end
