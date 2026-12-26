% main_Part2.m  -  Part 2: UAV aerodynamics and flight mechanics (driver)
%
%   1) SETUP       setupAircraft   data, meshes, aerodynamic parameters + aircraft printout
%   2) Task 1      task1_twist, postTask1                  twist of maximum e (min CDi)   -> res1
%                  task1_totalDrag, postTask1_totalDrag    twist of minimum CDi + CDv     -> res1d
%                  (both criteria are computed; twistCriterion selects the design twist)
%   3) Task 2      task2_trim      trim (alpha, ih), no slipstream    -> res2
%                  postTask2       prints and figures of Task 2
%   4) Task 3      task3_slipstream  trim + power loop with slipstream -> res3
%                  postTask3         prints and figures of Task 3
%                  (includes Method-2 check and static margin with slipstream)

clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(here);

%% ============================= 1) SETUP ==============================
data = setupAircraft(here);

%% ======================= 2) TASK 1: WING TWIST =======================
twistCriterion = 'totalDrag';     % 'totalDrag' (selected design) | 'oswald' (comparison)
runConvergence = false;           % true: mesh convergence of both criteria (several minutes)
opts1 = struct('runConvergence', runConvergence, 'Ntest', 2.^(3:9));   % Nw = 8 ... 512

% Criterion A: maximum Oswald efficiency (induced drag only)
res1 = task1_twist(data, opts1);
postTask1(data, res1);

% Criterion B: minimum total drag of the isolated wing, CDi + CDv
res1d = task1_totalDrag(data, res1, opts1);
postTask1_totalDrag(data, res1, res1d);

switch twistCriterion
    case 'totalDrag', theta_sel = res1d.theta_opt;
    case 'oswald',    theta_sel = res1.theta_opt;
    otherwise,        error('Unknown twistCriterion: %s', twistCriterion);
end
fprintf('\n>> Design twist used in Tasks 2 and 3 (%s): theta_t = %.2f deg\n', ...
        twistCriterion, rad2deg(theta_sel));

%% ================== 3) TASK 2: TRIM, NO SLIPSTREAM ===================
res2 = task2_trim(data, theta_sel);
postTask2(data, res2);

%% ======================= 4) TASK 3: SLIPSTREAM =======================
% pchip interpolants of the BEMT table; Pw.Q = V + V_W inside |y -+ bp| <= R (strip width 2R, no wake contraction).
% Fixed-point loop T = D/2 -> trim -> D (dragBuild). Required power P = 2 P(n).
% Stability: Cm_alpha and static margin from the same linear laws as Task 2,
% with Q frozen at the trim rpm.
res3 = task3_slipstream(data, theta_sel);
postTask3(data, res3);
