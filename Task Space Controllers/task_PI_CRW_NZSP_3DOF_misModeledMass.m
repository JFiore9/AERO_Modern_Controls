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

% Actuator datasheet:
tau_s           = 0.005;                      % [s] first order time constant (conservative vs. FR3 ~2 ms command latency)
tauMax_Nm       = [10; 30; 15];              % [N*m] (chosen)
tauDotMax_Nmps  = [1000; 1000; 1000];       % [N*m/s] (FR3 joint torque-rate limit)
ue              = [0; 12.2034; 1.2989];     % [N*m] holding torque
act.duMin       = -tauMax_Nm - ue;
act.duMax       =  tauMax_Nm - ue;
ue_true   = [0; 21.0324; 3.8968];           % [N*m] true holding torque

% Augmented Model
A_aug = [A, B; zeros(3,6), -eye(3)/tau_s];
B_aug = [zeros(6,3); eye(3)/tau_s];

A_true_aug = [A_true, B_true; zeros(3,6), -eye(3)/tau_s];
B_true_aug = [zeros(6,3); eye(3)/tau_s];

% End-effector position in cylindrical coordinates (rho, theta1, z) is controlled
prm = arm3Params();
qe  = [0; 0.122803; -1.236478];                 % Pick pose [rad]
[J, pe] = arm3Jacobian(qe, prm);
Jcyl = [J(1,:); 1, 0, 0; J(3,:)];          % d(rho, theta1, z)/dq at theta1 = 0
H = [Jcyl, zeros(3,6)];                    % task-space output [m, rad, m]
D = zeros(3,3);

% For output only: needs all states, torques, torque rates, and commands
C_log = [blkdiag(180/pi*eye(6), eye(3));
         zeros(3,9);
         zeros(3,6), -eye(3)/tau_s];
D_log = [zeros(9,3);
         eye(3);
         eye(3)/tau_s];

% Initial state
theta1_deg = 0.1;
theta2_deg = 0.1;
theta3_deg = 0.1;
theta1Dot_degps = 0;
theta2Dot_degps = 0;
theta3Dot_degps = 0;
tau1_Nm = 0;
tau2_Nm = 0;
tau3_Nm = 0;

x_k = [theta1_deg; theta2_deg; theta3_deg; theta1Dot_degps; theta2Dot_degps;...
       theta3Dot_degps; tau1_Nm; tau2_Nm; tau3_Nm];

% Designer chose
T_s = 0.002;
rhoCmd_m = 0;
theta1Cmd_rad = pi/2;
zCmd_m = 0.030;
theta1DotCmd_degps = 0;
theta2DotCmd_degps = 0;
theta3DotCmd_degps = 0;
tau1Cmd_Nm = 0;
tau2Cmd_Nm = 0;
tau3Cmd_Nm = 0;

% The values we are controlling
y_m = [rhoCmd_m;
       theta1Cmd_rad;
       zCmd_m];
% Task-space command is already in [m, rad, m]: no conversion
y_m_rad = y_m;
x_k     = [pi/180 * x_k(1:6); x_k(7:9)];

Q = eye(9);
Q(1,1) = 7610; % theta1
Q(2,2) = 262000; % theta2
Q(3,3) = 1190000; % theta3
Q(4,4) = 52; % theta1Dot
Q(5,5) = 8560; % theta2Dot
Q(6,6) = 7.5; % theta3Dot
Q(7,7) = 1.5; % tau1
Q(8,8) = 1; % tau2
Q(9,9) = 0.5; % tau3

R = eye(3);
R(1,1) = 89.5; % tau1 command
R(2,2) = 1; % tau2 command
R(3,3) = 2660; % tau3 command

% Integral weighting matrix 
% (p x p) - square, # of integrated/controlled outputs
Qi = eye(3);
Qi(1,1) = 144;       % theta1 Error
Qi(2,2) = 1e-07;       % theta2 Error
Qi(3,3) = 0.0146;       % theta3 Error
Di = diag(1./[2e-3, deg2rad(1.8), 0.6e-3]); Qi = Di'*Qi*Di;   % scale integrator errors to settling-band units (rho 2 mm, theta1 1.8 deg, z 0.6 mm): Qi entries above are per band, not per m or rad

% Control rate weighting matrix
% (m x m) - square, # of controls
S = eye(3);
S(1,1) = 4.14;
S(2,2) = 0.987;
S(3,3) = 22.5;

stepSize = 0.001;
t0_s = 0;
tf_s = 8;

% =======================
%     Control Logic
% =======================
% Design model and simulated plant are passed separately. Nominal: same model
% for both. Mismodeled-mass version: pass A_true_aug, B_true_aug as the plant.
% Calculate how new holding torque affects state at SS:
[~, GAMd] = c2d(A_true_aug, [B_true; zeros(3)], stepSize);

[t, y, K, PI12, PI22, E, yStar] = runPI_CRW_NZSP(A_aug, B_aug, A_true_aug, B_true_aug, H, D, C_log, D_log, ...
                                                 Q, R, Qi, S, T_s, x_k, y_m_rad, stepSize, t0_s, tf_s, GAMd, ue, ue_true);

% ==========================
%         Plotting
% ==========================

    
band = 2e-3;                             % [m] settling half-width
dp   = taskPos3DOF(y, qe, prm);          % Cartesian displacement [m]
p    = pe' + dp;                         % hand position [m]
rhoE = hypot(pe(1), pe(2));
dcyl = [hypot(p(:,1), p(:,2)) - rhoE, deg2rad(y(:,1)), p(:,3) - pe(3)];   % [m, rad, m]
bandCyl = [band; 0.02*abs(y_m(2)); 0.02*abs(y_m(3))];   % rho: 2 mm (zero step); theta1, z: 2% of step
scl  = [1e3, 180/pi, 1e3];
unit = {'mm', 'deg', 'mm'};
nm   = {'\Delta\rho', '\Delta\theta_1', '\Delta z'};

cmdStr = sprintf('$\\Delta\\rho^* = %.0f$ mm, $\\Delta\\theta_1^* = %.0f^\\circ$, $\\Delta z^* = %.0f$ mm', ...
                 1e3*y_m(1), rad2deg(y_m(2)), 1e3*y_m(3));
mStr = cell(1, 4);
for j = 1:3
    m = trackMetrics(t, dcyl(:,j), dcyl(1,j), y_m(j), bandCyl(j));
    mStr{j} = sprintf(['$%s$: $T_{R(90\\%%)} = %.2f$ s, $T_{S(\\pm %.3g\\,%s)} = %.2f$ s, ', ...
                       'OS $= %.1f\\%%$, $e_{ss} = %.2g$ %s'], ...
                      nm{j}, m.TR, scl(j)*bandCyl(j), unit{j}, m.TS, m.overshoot_pct, scl(j)*m.ss_err, unit{j});
end
pStar = [(rhoE + y_m(1))*cos(y_m(2)), (rhoE + y_m(1))*sin(y_m(2)), pe(3) + y_m(3)];
eN = vecnorm(p - pStar, 2, 2);           % 3-D position error [m]
mE = trackMetrics(t, eN, eN(1), 0, band);
mStr{4} = sprintf('$\\|\\mathbf{p} - \\mathbf{p}^*\\|$: $T_{S(%g\\,mm)} = %.2f$ s', 1e3*band, mE.TS);

tauAbs   = y(:,7:9) + ue';                       % absolute torque = holding + perturbation
tauMaxAb = max(abs(tauAbs));
tauDotMx = max(abs(y(:,13:15)));
limStr = sprintf(['$|\\tau|_{max} = [%.1f, %.1f, %.1f]$ N$\\cdot$m (lim $[%g, %g, %g]$), ', ...
                  '$|\\dot\\tau|_{max} = [%.0f, %.0f, %.0f]$ N$\\cdot$m/s (lim $[%g, %g, %g]$)'], ...
                  tauMaxAb, tauMax_Nm', tauDotMx, tauDotMax_Nmps');

% Flag (not enforce) actuator limits: is the ideal result physically achievable?
lim.Tmax  = tauMax_Nm;
lim.dTmax = tauDotMax_Nmps;
[limFlag, limMsg] = checkLimits(y, lim, ue);

titleStr = [{sprintf('PI-CRW-NZSP (mismodeled mass): %s, $T = %g$ s, $\\tau_{act} = %g$ s', cmdStr, T_s, tau_s)}, ...
            mStr, {limStr}, {limMsg}];

plot3DOF(t, y, yStar, ue, tauMax_Nm, tauDotMax_Nmps, titleStr, 3, limFlag, ...
         struct('dp', dcyl, 'dpTarget', y_m, 'band', bandCyl, 'scale', scl, ...
                'labels', {{'$\Delta\rho$ [mm]', '$\Delta\theta_1$ [deg]', '$\Delta z$ [mm]'}}));
saveFigSVG(3, mfilename, 'task_space');

% print the trim the QPM produced
fprintf('\n===== PI-CRW-NZSP trim =====\n');
fprintf('theta*   [deg] = %9.3f %9.3f %9.3f\n', yStar(1:3));
fprintf('dTau*   [N*m]  = %9.3f %9.3f %9.3f\n', yStar(10:12));
fprintf('tau* abs [N*m] = %9.3f %9.3f %9.3f\n', yStar(10:12) + ue');

printModes(polesToModes(log(E)/T_s), sprintf('PI-CRW-NZSP Closed-Loop, T = %g s', T_s), tau_s);


function [t, y, K, PI12, PI22, E, yStar] = runPI_CRW_NZSP(A_aug, B_aug, A_plant, B_plant, H, D, ...
                                                          C_log, D_log, Q, R, Qi, S, T_s, x_k, y_m_rad, ...
                                                          stepSize, t0_s, tf_s, GAMd, ue, ue_true)
    n = size(A_aug, 1);     % plant states
    m = size(B_aug, 2);     % controls
    p = size(H, 1);     % commanded / integrated outputs   

    % Build continuous augmented state space system
    A1 = [A_aug,       B_aug,       zeros(n, p);
          zeros(m, n), zeros(m, m), zeros(m, p);
          H,           D,           zeros(p, p)];
    B1 = [zeros(n, m);
          eye(m);
          zeros(p, m)];

    % Build augmented weighting matrix
    Q1 = blkdiag(Q, R, Qi);

    % Compute discrete matrices for controller
    [PHI_T, GAM_T] = c2d(A_aug, B_aug, T_s);
    [PI12, PI22] = qpmcalc(PHI_T - eye(n), GAM_T, H, D);

    x_str = PI12 * y_m_rad;                % trim state  x*
    u_str = PI22 * y_m_rad;                % trim control u*
    yStar = (C_log * x_str + D_log * u_str)';

    % Solve for Gains
    [K, ~, ~, ~, ~, E] = lqrdjv(A1, B1, Q1, S, T_s);
    K1 = K(:, 1:n);               % on x      (m x n)
    K2 = K(:, n+1:n+m);           % on u      (m x m)
    K3 = K(:, n+m+1:n+m+p);       % on yI     (m x p)

    % Precompute the nonZero constant term in control law:
    % u1 = (K1*PI12 + K2*PI22)*y_m - K1*x - K2*u - K3*yI
    N = (K1 * PI12 + K2 * PI22) * y_m_rad;

    u_k  = zeros(m, 1);           % actuator command (now a state; u(0) must be known)
    yI_k = zeros(p, 1);           % integrated command error
    u1_k = N - K1 * x_k - K2 * u_k - K3 * yI_k;   % rate command, held over T_s

    t  = t0_s;
    y  = [(C_log * x_k + D_log * u_k)', yI_k'];
    yI_k = yI_k + T_s * (H * x_k + D * u_k - y_m_rad);    % error integrator

    % =======================
    % TOP OF SIMULATION FRAME
    % =======================
    
    % Setup simulation frame
    frames  = round((tf_s - t0_s) / stepSize);
    hold_ct = 0;
    ct_max  = round(T_s / stepSize);
    % Compute discrete matrices for simulator (the plant)
    [PHI_step, GAM_step] = c2d(A_plant, B_plant, stepSize);
    
    for i = 1 : frames
        % ZOH
            if hold_ct == ct_max
                u1_k = N - K1 * x_k - K2 * u_k - K3 * yI_k;       % new rate command
                yI_k = yI_k + T_s * (H * x_k + D * u_k - y_m_rad);    % error integrator
                hold_ct = 0;
            end

        % Step forward CL system
        x_kp1 = PHI_step * x_k + GAM_step * u_k + GAMd * (ue - ue_true);
        u_k = u_k + stepSize * u1_k;

        y  = [y;  (C_log * x_kp1 + D_log * u_k)', yI_k'];
        t  = [t;  i * stepSize];

        % update hold count
        hold_ct = hold_ct + 1;
        x_k = x_kp1;
    % ==========================
    % BOTTOM OF SIMULATION FRAME
    % ==========================
    end
end
