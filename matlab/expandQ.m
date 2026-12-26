function Q = expandQ(Q, N)
% EXPANDQ  Scalar speed -> [N x 1] vector; a vector is checked against N.
%          Shared by liftingLine and liftingLineWingOnly.
%
% INPUTS
%   Q   double  speed [m/s]: scalar or [N x 1]
%   N   integer number of control points
% OUTPUTS
%   Q   [N x 1] speed at each control point
if isscalar(Q)
    Q = Q*ones(N, 1);
else
    Q = Q(:);
    assert(numel(Q) == N, 'Q must be scalar or have N elements');
end
end
