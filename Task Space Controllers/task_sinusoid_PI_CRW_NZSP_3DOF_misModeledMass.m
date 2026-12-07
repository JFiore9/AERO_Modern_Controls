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
% Sinusoid about the step set point: y*(t) = y_m + y_a * sin(w*t)
rhoCmd_m = 0;                       % center = the step set point [m, rad, m]
theta1Cmd_rad = pi/2;
zCmd_m = 0.030;
y_a = [0.010; deg2rad(20); 0.010];  % oscillation amplitudes [m, rad, m]; center +/- y_a stays inside the 7.5 deg validity radius
w_radps = 0.5;                      % [rad/s] command frequency (slowest closed-loop mode ~2.3 rad/s)
theta1DotCmd_degps = 0;
theta2DotCmd_degps = 0;
theta3DotCmd_degps = 0;
tau1Cmd_Nm = 0;
tau2Cmd_Nm = 0;
tau3Cmd_Nm = 0;

% Center (step set point) of the values we are controlling
y_m = [rhoCmd_m;
       theta1Cmd_rad;
       zCmd_m];
% Task-space command is already in [m, rad, m]: no conversion
y_m_rad = y_m;
y_a_rad = y_a;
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
tf_s = 4 * 2*pi/w_radps;            % four periods

% =======================
%     Control Logic
% =======================
% Design model and simulated plant are passed separately. Nominal: same model
% for both. Mismodeled-mass version: pass A_true_aug, B_true_aug as the plant.
% Calculate how new holding torque affects state at SS:
[~, GAMd] = c2d(A_true_aug, [B_true; zeros(3)], stepSize);

[t, y, K, PI12, PI22, E, yStar] = runSinePI_CRW_NZSP(A_aug, B_aug, A_true_aug, B_true_aug, H, D, C_log, D_log, ...
                                                 Q, R, Qi, S, T_s, x_k, y_m_rad, y_a_rad, w_radps, stepSize, t0_s, tf_s, GAMd, ue, ue_true);
yCmd = y_m' + sin(w_radps * t) * y_a';      % commanded (rho, theta1, z) [m, rad, m], one column each

% ==========================
%         Plotting
% ==========================

    
band = 2e-3;                             % [m] band passed to plot3DOF (left column is redrawn below)
dp   = taskPos3DOF(y, qe, prm);          % Cartesian displacement [m]
p    = pe' + dp;                         % hand position [m]
rhoE = hypot(pe(1), pe(2));
dcyl = [hypot(p(:,1), p(:,2)) - rhoE, deg2rad(y(:,1)), p(:,3) - pe(3)];   % [m, rad, m]
scl  = [1e3, 180/pi, 1e3];
unit = {'mm', 'deg', 'mm'};
nm   = {'\Delta\rho', '\Delta\theta_1', '\Delta z'};

cmdStr = sprintf('$[\\Delta\\rho^*, \\Delta\\theta_1^*, \\Delta z^*](t) = [%.0f\\,\\mathrm{mm}, %.0f^\\circ, %.0f\\,\\mathrm{mm}] + [%.0f\\,\\mathrm{mm}, %.0f^\\circ, %.0f\\,\\mathrm{mm}]\\sin(%g\\,t)$', ...
                 1e3*y_m(1), rad2deg(y_m(2)), 1e3*y_m(3), 1e3*y_a(1), rad2deg(y_a(2)), 1e3*y_a(3), w_radps);

% Steady-state amplitude ratio and phase lag: least-squares fit of
% a*sin(wt) + b*cos(wt) + c over the last two periods (transient gone)
ss  = t >= t(end) - 2*2*pi/w_radps;
Phi = [sin(w_radps*t(ss)), cos(w_radps*t(ss)), ones(nnz(ss),1)];
mStr = cell(1, 4);
for j = 1:3
    c   = Phi \ dcyl(ss,j);
    amp = hypot(c(1), c(2)) / y_a(j);              % output / command amplitude
    lag = -atan2d(c(2), c(1));                     % [deg], positive = output lags
    eMx = max(abs(dcyl(ss,j) - yCmd(ss,j)));       % peak tracking error
    mStr{j} = sprintf('$%s$: $|y|/|y^*| = %.3f$, lag $= %.1f^\\circ$, max $|e| = %.2f$ %s', ...
                      nm{j}, amp, lag, scl(j)*eMx, unit{j});
end
pStar = [(rhoE + yCmd(:,1)).*cos(yCmd(:,2)), (rhoE + yCmd(:,1)).*sin(yCmd(:,2)), pe(3) + yCmd(:,3)];
eN = vecnorm(p - pStar, 2, 2);           % 3-D hand tracking error [m]
mStr{4} = sprintf('$\\|\\mathbf{p} - \\mathbf{p}^*(t)\\|_{max}$ (last two periods) $= %.1f$ mm', 1e3*max(eN(ss)));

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

titleStr = [{sprintf('PI-CRW-NZSP sinusoid (mismodeled mass): %s, $T = %g$ s, $\\tau_{act} = %g$ s', cmdStr, T_s, tau_s)}, ...
            mStr, {limStr}, {limMsg}];

plot3DOF(t, y, yStar, ue, tauMax_Nm, tauDotMax_Nmps, titleStr, 3, limFlag, ...
         struct('dp', dcyl, 'dpTarget', y_m, 'band', band, 'scale', scl, ...
                'labels', {{'$\Delta\rho$ [mm]', '$\Delta\theta_1$ [deg]', '$\Delta z$ [mm]'}}));
lab = {'$\Delta\rho$ [mm]', '$\Delta\theta_1$ [deg]', '$\Delta z$ [mm]'};
for j = 1:3                          % left column: response vs moving command (replaces target/band lines)
    subplot(4,2,2*j-1); cla; plot(t, scl(j)*dcyl(:,j)); hold on; grid on
    plot(t, scl(j)*yCmd(:,j), 'k--'); ylabel(lab{j})
    if j == 1, legend('response', 'command', 'Location', 'best'); end
end
saveFigSVG(3, mfilename, 'task_space');

printModes(polesToModes(log(E)/T_s), sprintf('PI-CRW-NZSP Closed-Loop, T = %g s', T_s), tau_s);


function [t, y, K, PI12, PI22, E, yStar] = runSinePI_CRW_NZSP(A_aug, B_aug, A_plant, B_plant, H, D, ...
                                                          C_log, D_log, Q, R, Qi, S, T_s, x_k, y_m_rad, ...
                                                          y_a_rad, w_radps, stepSize, t0_s, tf_s, GAMd, ue, ue_true)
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

    x_str = PI12 * y_m_rad;                % trim at the center of the command (plot reference)
    u_str = PI22 * y_m_rad;
    yStar = (C_log * x_str + D_log * u_str)';

    % Solve for Gains
    [K, ~, ~, ~, ~, E] = lqrdjv(A1, B1, Q1, S, T_s);
    K1 = K(:, 1:n);               % on x      (m x n)
    K2 = K(:, n+1:n+m);           % on u      (m x m)
    K3 = K(:, n+m+1:n+m+p);       % on yI     (m x p)

    % NZSP feedforward gain; the command changes, so N*y*(t_k) is formed at each update
    % u1 = (K1*PI12 + K2*PI22)*y*(t) - K1*x - K2*u - K3*yI
    N = K1 * PI12 + K2 * PI22;
    yCmd = @(tk) y_m_rad + y_a_rad * sin(w_radps * tk);

    u_k  = zeros(m, 1);           % actuator command (now a state; u(0) must be known)
    yI_k = zeros(p, 1);           % integrated command error
    u1_k = N * yCmd(t0_s) - K1 * x_k - K2 * u_k - K3 * yI_k;   % rate command, held over T_s

    t  = t0_s;
    y  = [(C_log * x_k + D_log * u_k)', yI_k'];
    yI_k = yI_k + T_s * (H * x_k + D * u_k - yCmd(t0_s));    % error integrator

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
                u1_k = N * yCmd(t0_s + (i-1)*stepSize) - K1 * x_k - K2 * u_k - K3 * yI_k;       % new rate command
                yI_k = yI_k + T_s * (H * x_k + D * u_k - yCmd(t0_s + (i-1)*stepSize));    % error integrator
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
