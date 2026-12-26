function out = liftingLine(Gw, Gh, Pw, Ph, alpha)
% LIFTINGLINE  Prandtl lifting line with vortex horseshoes (lecture M1_L2),
%              wing + horizontal tail solved as ONE coupled system A*Gamma = rhs.
%
% INPUTS
%   Gw, Gh  struct  geometry from wingGeometry (+ placeSurface for the tail):
%                   X [(N+1)x3], Xm [Nx3], dy, c, theta [Nx1], S, AR, MAC, N
%   Pw, Ph  struct  aerodynamic parameters from aeroParams:
%                   a0 [1/rad], alphaL0 [rad], Cm_ac, Cdv (optional),
%                   inc [rad] incidence w.r.t. the boom (iw, ih),
%                   Q [m/s] local speed at the control points (scalar or [Nx1])
%   alpha   double  angle of attack of the wing chord [rad]
% OUTPUTS
%   out     struct  out.w, out.h: per surface CL, CDi, CDv, CD, S, AR, MAC, Gamma,
%                   alpha_ind, cl, y (the wing also e and Cm_c4);
%                   total CL, CDi, CDv, CD (referred to Qref^2*Sw), mean downwash
%                   at the tail eps, Vk, iinf, kinf
%
% Local angle of attack of each section: alpha + theta + (P.inc - Pw.inc)
%   wing: alpha + theta_w          tail: alpha - iw + ih - eps (eps comes from A_hw)

%% ---- unpack and directions ----
Nw = Gw.N; cw = Gw.c; dyw = Gw.dy; Sw = Gw.S; ARw = Gw.AR; MACw = Gw.MAC;
Nh = Gh.N; ch = Gh.c; dyh = Gh.dy; Sh = Gh.S; ARh = Gh.AR; MACh = Gh.MAC;

N = Nw + Nh;

a0w = Pw.a0;  Cl0w = -a0w*Pw.alphaL0;
a0h = Ph.a0;  Cl0h = -a0h*Ph.alphaL0;

Qw = expandQ(Pw.Q, Nw);
Qh = expandQ(Ph.Q, Nh);
Q  = [Qw; Qh];
Qref = Qw(1);                                  % reference speed (tip = freestream)

iinf = [cos(alpha), 0, sin(alpha)]; kinf = [-sin(alpha), 0, cos(alpha)];

XAw = Gw.X(1:end-1, :);   % nodes 1 ... N     (end A of each horseshoe)
XBw = Gw.X(2:end, :);     % nodes 2 ... N+1   (end B of each horseshoe)
XAh = Gh.X(1:end-1, :);   % nodes 1 ... N     (end A of each horseshoe)
XBh = Gh.X(2:end, :);     % nodes 2 ... N+1   (end B of each horseshoe)

%% ---- influence tensor ----
[Vww, Viiw] = solveVelocity(Gw.Xm, XAw, XBw, iinf, true );   % Nw x Nw x 3
[Vhh, Viih] = solveVelocity(Gh.Xm, XAh, XBh, iinf, true );   % Nh x Nh x 3
[Vwh, ~   ] = solveVelocity(Gw.Xm, XAh, XBh, iinf, false);   % Nw x Nh x 3  (tail -> wing)
[Vhw, ~   ] = solveVelocity(Gh.Xm, XAw, XBw, iinf, false);   % Nh x Nw x 3  (wing -> tail)

%% ---- system  A*Gamma = rhs ----
% Matrix A is split into 4 sub-blocks according to the coupling and
% mutual influence between the horizontal stabilizer and the wing

[Aww, Vkww] = influenceCoefficients(Vww, Viiw, cw, a0w, kinf, true);
[Awh, Vkwh] = influenceCoefficients(Vwh, [], cw, a0w, kinf, false);
[Ahw, Vkhw] = influenceCoefficients(Vhw, [], ch, a0h, kinf, false);
[Ahh, Vkhh] = influenceCoefficients(Vhh, Viih, ch, a0h, kinf, true);

% Global matrix
A = [Aww, Awh; Ahw, Ahh];

% Right-hand side: 1/2 c Q (Cl0 + a0 (alpha + theta)), theta referred to the wing chord
dInc = Ph.inc - Pw.inc;                        % tail incidence w.r.t. wing chord (ih - iw)
rhsw = 0.5*cw.*Qw.*(Cl0w + a0w*(alpha + Gw.theta));
rhsh = 0.5*ch.*Qh.*(Cl0h + a0h*(alpha + Gh.theta + dInc));
rhs  = [rhsw; rhsh];

Gamma = A\rhs;

%% ---- induced velocity and angle ----
iW = 1:Nw;   iH = Nw+1:Nw+Nh;
Gam_w = Gamma(iW);   Gam_h = Gamma(iH);

Vk        = [Vkww Vkwh; Vkhw Vkhh];            % (Vij . kinf), global
alpha_ind = (Vk*Gamma) ./ Q;                   % negative = downwash
aiw = alpha_ind(iW);   aih = alpha_ind(iH);

Clw = 2*Gam_w ./ (cw.*Qw);
Clh = 2*Gam_h ./ (ch.*Qh);

% Downwash of the WING ONLY at the tail (block A_hw)
eps_h = -(Vkhw*Gam_w) ./ Qh;                   % [Nh x 1], positive = downwash
eps   = sum(eps_h.*ch.*dyh) / Sh;              % chord-weighted mean

%% ---- coefficients (each surface with its own S and Q) ----
Qrefh = Qh(1);

CLw  =  2*sum(Qw.*Gam_w.*dyw) / (Qref^2*Sw);
CDiw = -2*sum(Qw.*Gam_w.*dyw.*aiw) / (Qref^2*Sw);
CLh  =  2*sum(Qh.*Gam_h.*dyh) / (Qrefh^2*Sh);
CDih = -2*sum(Qh.*Gam_h.*dyh.*aih) / (Qrefh^2*Sh);

CDvw = 0;  CDvh = 0;
if isfield(Pw, 'Cdv') && ~isempty(Pw.Cdv)
    CDvw = sum(Pw.Cdv(Clw).*Qw.^2.*cw.*dyw) / (Qref^2*Sw);
end
if isfield(Ph, 'Cdv') && ~isempty(Ph.Cdv)
    CDvh = sum(Ph.Cdv(Clh).*Qh.^2.*ch.*dyh) / (Qrefh^2*Sh);
end

ew = CLw^2/(pi*ARw*CDiw);                      % e of the wing (NaN guard if CDiw = 0)
% Wing c/4 pitching moment weighted with the local dynamic pressure.
% NOTE: this is only for Task 3 (propeller slipstream, non-uniform Q). With
% uniform Q (Tasks 1 and 2) the factor is 1 and Cm_c4 = Pw.Cm_ac.
Cm_c4 = Pw.Cm_ac * sum(Qw.^2.*cw.^2.*dyw) / (Qref^2*sum(cw.^2.*dyw));

%% ---- pack the output struct ----
out.w = struct('CL', CLw, 'CDi', CDiw, 'CDv', CDvw, 'CD', CDiw+CDvw, 'e', ew, ...
               'Cm_c4', Cm_c4, 'S', Sw, 'AR', ARw, 'MAC', MACw, ...
               'Gamma', Gam_w, 'alpha_ind', aiw, 'cl', Clw, 'y', Gw.y);
out.h = struct('CL', CLh, 'CDi', CDih, 'CDv', CDvh, 'CD', CDih+CDvh, ...
               'S', Sh, 'AR', ARh, 'MAC', MACh, ...
               'Gamma', Gam_h, 'alpha_ind', aih, 'cl', Clh, 'y', Gh.y);
% Total of the aircraft: dimensional forces (each surface with its own Q and S),
% non-dimensionalized with the wing reference (Qref, Sw)
qS_w = Qref^2*Sw;   qS_h = Qrefh^2*Sh;
out.CL  = (CLw*qS_w + CLh*qS_h) / qS_w;
out.CDi = (CDiw*qS_w + CDih*qS_h) / qS_w;
out.CDv = (CDvw*qS_w + CDvh*qS_h) / qS_w;
out.CD  = out.CDi + out.CDv;

out.eps = eps;   out.Vk = Vk;   out.iinf = iinf;   out.kinf = kinf;

end
