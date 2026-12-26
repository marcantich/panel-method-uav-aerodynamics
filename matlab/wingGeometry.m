function G = wingGeometry(g, N, theta_t)
% WINGGEOMETRY  Straight trapezoidal wing discretized in N slices for the
%               horseshoe-vortex lifting line (lecture M1_L2, slide 23).
%
% INPUTS
%   g        struct   g.b [m], g.cr [m], g.ct [m]
%   N        integer  number of slices (horseshoes)
%   theta_t  double   (optional, default 0) tip twist [rad], linear in |y|, negative = washout
% OUTPUTS
%   G   struct
%     G.b, G.S, G.AR, G.taper, G.MAC, G.y_MAC, G.MAC_int   planform scalars (analytic; MAC_int is a check)
%     G.N        number of slices
%     G.X        [(N+1) x 3] nodes X_i of the horseshoes, on the c/4 line (x = z = 0), uniform in y
%     G.Xm       [N x 3] control points X_{i+1/2} (c/4 of the mid-section of each slice)
%     G.y        [N x 1] spanwise coordinate of the control points
%     G.dy       [N x 1] slice width Delta y_i
%     G.c        [N x 1] chord at the control points c_{i+1/2}
%     G.theta    [N x 1] twist at the control points theta_{i+1/2}
%     G.theta_t  tip twist used [rad]

if nargin < 3, theta_t = 0; end

G.b      = g.b;
G.S      = (g.cr + g.ct)/2 * g.b;
G.AR     = g.b^2 / G.S;
G.taper  = g.ct / g.cr;
G.MAC    = (2/3) * g.cr * (1 + G.taper + G.taper^2) / (1 + G.taper);
G.y_MAC  = (g.b/6) * (1 + 2*G.taper) / (1 + G.taper);

chord    = @(y) g.cr + (g.ct - g.cr) * abs(2*y/g.b);
G.MAC_int = integral(@(y) chord(y).^2, -g.b/2, g.b/2) / G.S;

G.N  = N;

yn = linspace(-g.b/2, g.b/2, N+1).';          % [(N+1) x 1], -b/2 ... b/2

G.X  = [zeros(N+1, 1), yn, zeros(N+1, 1)];
G.Xm = (G.X(1:end-1, :) + G.X(2:end, :)) / 2;
G.y  = G.Xm(:, 2);
G.dy = diff(yn);
G.c     = chord(G.y);
G.theta_t = theta_t;
G.theta   = theta_t * abs(2*G.y/g.b);

end
