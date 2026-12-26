function R = solveCSV(panel, a, alpha_deg, c, Nel)
% SOLVECSV  Constant-strength vortex panel method for one angle of attack.
%
% INPUTS
%   panel      struct  from panelGeometry
%   a          [NxN]   influence matrix (getInfluenceCoefficient, once per geometry)
%   alpha_deg  double  angle of attack [deg]
%   c          double  chord
%   Nel        (optional) row replaced by the Kutta condition
% OUTPUTS
%   R   struct with alpha, gamma, Cp, Cl_KJ, Cl_p, Cd_p, Cx, Cz, Cm_LE, Cm_c4, xcp
if nargin < 5
    Nel = [];
end

Qinf = [cosd(alpha_deg);sind(alpha_deg)];          % unit free stream

b = getIndependentTerm(panel, Qinf);
[ak, bk, Nel] = applyKutta(a, b, panel.N, Nel);

gamma = ak\bk;
gamma(Nel) = 1/2*(gamma(Nel-1)+gamma(Nel+1));      % smooth the replaced panel

R.alpha = alpha_deg;
R.gamma = gamma;
R.Cl_KJ = getLiftdistribution(gamma, Qinf, c, panel);
[R.Cp, R.Cl_p, R.Cd_p, R.Cx, R.Cz] = getPressuredistribution(gamma, Qinf, c, panel);
[R.Cm_LE, R.Cm_c4, R.xcp] = getMomentdistribution(R.Cp, R.Cz, c, panel);

end
