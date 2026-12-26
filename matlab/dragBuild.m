function D = dragBuild(data, out)
% DRAGBUILD  Total drag of the UAV from a lifting-line solution.
%            Fuselage and miscellaneous drag (f_fus, f_misc) are fractions of the
%            TOTAL parasite drag, so the surfaces make up the remainder (45 % with
%            the values of the statement).
%
% INPUTS
%   data   struct  from setupAircraft
%   out    struct  from liftingLine (its sums of D_w, D_h, D_i already include the
%                  local velocity Q of the slipstream)
% OUTPUTS
%   D      struct, all drags in [N]: wing, htail, vtail, sup, fus, misc, par,
%          ind_w, ind_h, ind, total; CD (referred to q*Sw) and LD (= W/D)

q  = data.fl.q;                          % free-stream dynamic pressure [Pa]
Sw = data.Gw.S;   Sh = data.Gh.S;        % reference areas [m^2]

%% ---- Parasite drag of the surfaces ----
% liftingLine returns each coefficient referred to its own area and to the
% free-stream velocity (velocity at the tip, outside the wakes).
D.wing  = out.w.CDv * q * Sw;
D.htail = out.h.CDv * q * Sh;
D.vtail = data.CdNACA(0) * q * data.vtail.S;      % symmetric flow: Cl = 0
D.sup   = D.wing + D.htail + D.vtail;

%% ---- Total parasite drag ----
f_sup  = 1 - data.f_fus - data.f_misc;            % share of the surfaces (0.45)
D.par  = D.sup / f_sup;
D.fus  = data.f_fus  * D.par;
D.misc = data.f_misc * D.par;

%% ---- Induced drag (wing + horizontal tail) ----
D.ind_w = out.w.CDi * q * Sw;
D.ind_h = out.h.CDi * q * Sh;
D.ind   = D.ind_w + D.ind_h;

%% ---- Total drag = induced + parasite ----
D.total = D.ind + D.par;

D.CD = D.total / (q * Sw);
D.LD = data.fl.W / D.total;
end
