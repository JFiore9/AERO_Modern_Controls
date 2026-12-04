clear, clc
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), '..', 'functions')))
set(groot,'defaultTextInterpreter','latex')
set(groot,'defaultLegendInterpreter','latex')
set(groot,'defaultAxesTickLabelInterpreter','latex')

% Linearized project state space model
% The state vector is x = [theta1, theta2, theta3, theta1_dot, theta2_dot, theta3_dot]^T
% The control vector is u = [tau1, tau2, tau3]^T 
A = [0, 0, 0, 1, 0, 0;
    0, 0, 0, 0, 1, 0;
    0, 0, 0, 0, 0, 1;
    0, 0, 0, -1.2227, 0, 0;
    0, 9.2708, 4.6735, 0, -1.7079, 2.5928;
    0, -57.5086, -50.5296, 0, 2.5928, -12.1597];
B = [0, 0, 0;
    0, 0, 0;
    0, 0, 0;
    2.4454, 0, 0;
    0, 3.4158, -5.1855;
    0, -5.1855, 24.3195];
C = eye(6);
D = zeros(6,3);

% Initial state
theta1Initial_deg = 5;
theta2Initial_deg = 5;
theta3Initial_deg = 2;
theta1DotInitial_degps = 0;
theta2DotInitial_degps = 0;
theta3DotInitial_degps = 0;
tau1Initial_Nm = 0;
tau2Initial_Nm = 0;
tau3Initial_Nm = 0;
x_k = [deg2rad([theta1Initial_deg; theta2Initial_deg; theta3Initial_deg; ...
                theta1DotInitial_degps; theta2DotInitial_degps; theta3DotInitial_degps]); ...
       tau1Initial_Nm; tau2Initial_Nm; tau3Initial_Nm];

T_s = 0.002;                            % Sample Time 

% Include actuators
act.tau = 0.005;                    % [s] first order time constant (conservative vs. FR3 ~2 ms command latency)
act.Tmax  = [10; 30; 15];              % [N*m] 
act.dTmax = [1000; 1000; 1000];     % [N*m/s] (FR3 joint torque-rate limit)
ue        = [0; 12.2034; 1.2989];     % [N*m] holding torque

% Augmented Model
A_aug = [A, B; zeros(3,6), -eye(3)/act.tau];
B_aug = [zeros(6,3); eye(3)/act.tau];

% Outputs: 9 states, 3 commands, 3 torque rates 
C_log = [blkdiag(180/pi*eye(6), eye(3)); zeros(3,9); A_aug(7:9,:)];
D_log = [zeros(9,3); eye(3); B_aug(7:9,:)];

% Designer Selected
Q = eye(9);
Q(1,1) = 171000;   % theta1, base yaw         
Q(2,2) = 93400;   % theta2, shoulder         
Q(3,3) = 439000;   % theta3, elbow            
Q(4,4) = 4560;     % theta1_dot               
Q(5,5) = 2660;     % theta2_dot               
Q(6,6) = 11200;     % theta3_dot               
Q(7,7) = 93;     % tau1, base actuator
Q(8,8) = 0.5;     % tau2, shoulder actuator
Q(9,9) = 1460;     % tau3, elbow actuator

R = eye(3);
R(1,1) = 269;   % tau1 command   
R(2,2) = 3;   % tau2 command   
R(3,3) = 20;   % tau3 command   

stepSize = 0.001;
t0_s = 0;
tf_s = 8;

[t, y, K, Qhat, Rhat, M, P, E] = runSDR(A_aug, B_aug, C_log, D_log, ...
    Q, R, T_s, x_k, zeros(9,1), act, stepSize, t0_s, tf_s, ue);

yStar = zeros(1, size(y,2));   % regulator: setpoint is the linearization pose
y_m   = zeros(3,1);

% ==========================
%         Plotting
% ==========================

    
prm = arm3Params();
qe  = [0; 0.122803; -1.236478];               % Pick pose [rad]
band = 2e-3;                             % [m] settling half-width
dp   = taskPos3DOF(y, qe, prm);
ax   = 'xyz';

cmdStr = sprintf('$\\Delta p^* = [%.0f, %.0f, %.0f]$ mm', 1e3*y_m);
mStr = cell(1, 4);
for j = 1:3
    m = trackMetrics(t, dp(:,j), dp(1,j), y_m(j), band);
    mStr{j} = sprintf(['$\\Delta %s$: $T_{R(90\\%%)} = %.2f$ s, $T_{S(\\pm %g\\,mm)} = %.2f$ s, ', ...
                       'OS $= %.1f\\%%$, $e_{ss} = %.2g$ mm'], ...
                      ax(j), m.TR, 1e3*band, m.TS, m.overshoot_pct, 1e3*m.ss_err);
end
eN = vecnorm(dp - y_m', 2, 2);           % 3-D position error [m]
mE = trackMetrics(t, eN, eN(1), 0, band);
mStr{4} = sprintf('$\\|\\Delta p - \\Delta p^*\\|$: $T_{S(%g\\,mm)} = %.2f$ s', 1e3*band, mE.TS);

tauAbs   = y(:,7:9) + ue';                       % absolute torque = holding + perturbation
tauMaxAb = max(abs(tauAbs));
tauDotMx = max(abs(y(:,13:15)));
limStr = sprintf(['$|\\tau|_{max} = [%.1f, %.1f, %.1f]$ N$\\cdot$m (lim $[%g, %g, %g]$), ', ...
                  '$|\\dot\\tau|_{max} = [%.0f, %.0f, %.0f]$ N$\\cdot$m/s (lim $[%g, %g, %g]$)'], ...
                  tauMaxAb, act.Tmax', tauDotMx, act.dTmax');

% Flag (not enforce) actuator limits: is the ideal result physically achievable?
[limFlag, limMsg] = checkLimits(y, act, ue);

titleStr = [{sprintf('SDR: %s, $T = %g$ s, $\\tau_{act} = %g$ s', cmdStr, T_s, act.tau)}, ...
            mStr, {limStr}, {limMsg}];

plot3DOF(t, y, yStar, ue, act.Tmax, act.dTmax, titleStr, 3, limFlag, ...
         struct('dp', dp, 'dpTarget', y_m, 'band', band));
saveFigSVG(3, mfilename, 'task_space');

printModes(polesToModes(log(E)/T_s), sprintf('SDR Closed-Loop, T = %g s', T_s), act.tau);



function [t, y, K, Qhat, Rhat, M, P, E] = runSDR(A, B, C, D, Q, R, T_s, x_k, x_cmd, act, stepSize, t0_s, tf_s, ue)
    [K, Qhat, Rhat, M, P, E] = lqrdjv(A, B, Q, R, T_s);

    hold_ct = 0;
    ct_max  = round(T_s / stepSize);
    frames  = round((tf_s - t0_s) / stepSize);
    [PHI_h, GAM_h] = c2d(A, B, stepSize);

    u_k = K * (x_cmd - x_k);          % unconstrained: limits are flagged, not enforced
    y = (C * x_k + D * u_k)';
    t = t0_s;

    for i = 1:frames
        if hold_ct == ct_max
            u_k = K * (x_cmd - x_k);
            hold_ct = 0;
        end
        x_kp1 = PHI_h * x_k + GAM_h * u_k;
        y = [y; (C * x_kp1 + D * u_k)'];
        t = [t; i * stepSize];
        hold_ct = hold_ct + 1;
        x_k = x_kp1;
    end
end

