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
% Create the state space matrices for the actual model
% Controller doesn't know arm is picking up mass
A_true = [0, 0, 0, 1, 0, 0;
          0, 0, 0, 0, 1, 0;
          0, 0, 0, 0, 0, 1;
          0, 0, 0, -0.6118, 0, 0;
          0, 10.8562, 6.4251, 0, -1.0476, 1.4531;
          0, -47.5100, -41.3637, 0, 1.4531, -4.0636];
B_true = [0, 0, 0;
          0, 0, 0;
          0, 0, 0;
          1.2236, 0, 0;
          0, 2.0951, -2.9061;
          0, -2.9061, 8.1272];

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

% Sample Rate
T_s = 0.002;                            

% Include actuators
act.tau = 0.005;                    % [s] first order time constant (conservative vs. FR3 ~2 ms command latency)
act.Tmax  = [10; 30; 15];              % [N*m]
act.dTmax = [1000; 1000; 1000];     % [N*m/s] (FR3 joint torque-rate limit)
ue        = [0; 12.2034; 1.2989];     % [N*m] holding torque
ue_true   = [0; 21.0324; 3.8968];     % [N*m] true holding torque

% Augment Model for actuators
A_aug = [A, B; zeros(3,6), -eye(3)/act.tau];
B_aug = [zeros(6,3); eye(3)/act.tau];

A_true_aug = [A_true, B_true; zeros(3,6), -eye(3)/act.tau];
B_true_aug = [zeros(6,3); eye(3)/act.tau];

% Outputs: 9 states, 3 commands, 3 torque rates 
C_log = [blkdiag(180/pi*eye(6), eye(3)); zeros(3,9); A_aug(7:9,:)];
D_log = [zeros(9,3); eye(3); B_aug(7:9,:)];

% whatever is chosen to be controlled
prm = arm3Params();
qe  = [0; 0.122803; -1.236478];                 % Pick pose [rad]
[J, pe] = arm3Jacobian(qe, prm);
Jcyl = [J(1,:); 1, 0, 0; J(3,:)];          % d(rho, theta1, z)/dq at theta1 = 0 (same output as the other task designs)
H = [Jcyl, zeros(3,6)];                    % task-space output [m, rad, m]

[~, m] = size(B);
[p, n] = size(H);

% Designer Selected
% State weighting matrix 
% (n x n) - square, # of states
Q = eye(n);
Q(1,1) = 1000000;   % theta1, base yaw         
Q(2,2) = 27400;   % theta2, shoulder         
Q(3,3) = 150000;   % theta3, elbow            
Q(4,4) = 134000;     % theta1_dot               
Q(5,5) = 21.5;     % theta2_dot               
Q(6,6) = 59;     % theta3_dot               
Q(7,7) = 4;     % tau1, base actuator
Q(8,8) = 0.5;     % tau2, shoulder actuator
Q(9,9) = 1;     % tau3, elbow actuator

% Control weighting matrix 
% (m x m) - square, # of controls
R = eye(m);
R(1,1) = 3890;   % tau1 command   
R(2,2) = 0.5;   % tau2 command   
R(3,3) = 44.5;   % tau3 command  

% Integral weighting matrix 
% (p x p) - square, # of integrated/controlled outputs
Qi = eye(p);
Qi(1,1) = 0.049;       % theta1 Error
Qi(2,2) = 26.6;       % theta2 Error
Qi(3,3) = 0.00401;       % theta3 Error
Di = diag(1./[2e-3, deg2rad(1.8), 0.6e-3]); Qi = Di'*Qi*Di;   % scale integrator errors to settling-band units (rho 2 mm, theta1 1.8 deg, z 0.6 mm): Qi entries above are per band, not per m or rad

stepSize = 0.001;
t0_s = 0;
tf_s = 8;
yI_k = zeros(p,1);

% Calculate how new holding torque affects state at SS:
[~, GAMd] = c2d(A_true_aug, [B_true; zeros(3)], stepSize);

[t, y, K, Qhat, Rhat, M, P, E] = runPI_SDR(A_aug, B_aug, A_true_aug, ...
    B_true_aug, H, C_log, D_log, GAMd, Q, Qi, R, T_s, x_k, yI_k, ue_true, act, stepSize, ...
    t0_s, tf_s, ue);

yStar = zeros(1, size(y,2));   % regulator: setpoint is the linearization pose
y_m   = zeros(3,1);

% ==========================
%         Plotting
% ==========================

    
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

titleStr = [{sprintf('PI-SDR (mismodeled mass): %s, $T = %g$ s, $\\tau_{act} = %g$ s', cmdStr, T_s, act.tau)}, ...
            mStr, {limStr}, {limMsg}];

plot3DOF(t, y, yStar, ue, act.Tmax, act.dTmax, titleStr, 3, limFlag, ...
         struct('dp', dp, 'dpTarget', y_m, 'band', band));
saveFigSVG(3, mfilename, 'task_space');

printModes(polesToModes(log(E)/T_s), sprintf('PI-SDR Closed-Loop, T = %g s', T_s), act.tau);


function [t, y, K, Qhat, Rhat, M, P, E] = runPI_SDR(A_aug, B_aug, A_true_aug, B_true_aug, H, C_log, D_log, GAMd, Q, Qi, R, T_s, x_k, yI_k, ue_true, act, stepSize, t0_s, tf_s, ue)
    n = size(A_aug, 1);     % plant states
    m = size(B_aug, 2);     % controls
    p = size(H, 1);     % commanded / integrated outputs 

    % Augment model for integral
    A_i = [A_aug, zeros(n,p); H, zeros(p,p)];
    B_i = [B_aug; zeros(p,m)];
    Q_i = blkdiag(Q, Qi);

    [K, Qhat, Rhat, M, P, E] = lqrdjv(A_i, B_i, Q_i, R, T_s);
    K1 = K(:, 1:n);
    K2 = K(:, n+1:n+p);

    % Setup simulation frame
    hold_ct = 0;
    ct_max  = round(T_s / stepSize);
    frames  = round((tf_s - t0_s) / stepSize);
    [truePHI_h, trueGAM_h] = c2d(A_true_aug, B_true_aug, stepSize);

    u_k  = -K1 * x_k - K2 * yI_k;     % unconstrained: limits are flagged, not enforced
    y    = [(C_log * x_k + D_log * u_k)', yI_k'];
    yI_k = yI_k + T_s * H * x_k;      % integrate theta
    t = t0_s;

    for i = 1:frames
        if hold_ct == ct_max
            u_k  = -K1 * x_k - K2 * yI_k;
            yI_k = yI_k + T_s * H * x_k;  % integrate theta
            hold_ct = 0;
        end
        x_kp1 = truePHI_h * x_k + trueGAM_h * u_k + GAMd * (ue - ue_true);
        y = [y; (C_log * x_kp1 + D_log * u_k)', yI_k'];
        t = [t; i * stepSize];
        hold_ct = hold_ct + 1;
        x_k = x_kp1;
    end
end

