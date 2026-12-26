function a = getInfluenceCoefficient(panel)
% GETINFLUENCECOEFFICIENT  Influence matrix of the constant-strength vortex panel
%                          method (zero tangential velocity at the inner side of
%                          each control point).
%
% INPUTS
%   panel   struct  from panelGeometry
% OUTPUTS
%   a       [NxN]   a(i,j) = tangential velocity at control point i induced by
%                   panel j with unit gamma (independent of alpha)

N = panel.N;
a = zeros(N, N);
for i = 1:N
    xci = panel.xc(i);
    zci = panel.zc(i);
    for j = 1:N
        if i == j
            a(i, j) = -0.5;            % self-influence, inner side (set by hand)
        else
            l = panel.l(j);
            xj = panel.x(j);    zj = panel.z(j);
            xj_1 = panel.x(j+1); zj_1 = panel.z(j+1);

            % Control point i in the local axes of panel j
            xciLoc = (xci-xj)*panel.ca(j)-(zci-zj)*panel.sa(j);
            zciLoc = (xci-xj)*panel.sa(j)+(zci-zj)*panel.ca(j);

            r1 = sqrt((xci-xj)^2+(zci-zj)^2);
            r2 = sqrt((xci-xj_1)^2+(zci-zj_1)^2);
            theta1 = atan2(zciLoc, xciLoc);
            theta2 = atan2(zciLoc, xciLoc-l);

            % Unit vortex panel, local axes (sign so that gamma>0 gives lift>0)
            uLoc = (theta2-theta1)/(2*pi);
            wLoc = log(r2^2/r1^2)/(4*pi);

            % Back to global axes and projection on the tangent of panel i
            u = uLoc*panel.ca(j)+wLoc*panel.sa(j);
            w = -uLoc*panel.sa(j)+wLoc*panel.ca(j);
            a(i, j) = u*panel.ca(i)-w*panel.sa(i);
        end
    end
end

end
