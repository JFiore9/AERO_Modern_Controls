clear, clc
set(groot,'defaultTextInterpreter','latex')
set(groot,'defaultLegendInterpreter','latex')
set(groot,'defaultAxesTickLabelInterpreter','latex')

% Linearized project state space model
% The state vector is x = [theta1, theta2, theta3, theta1_dot, theta2_dot, theta3_dot]^T
% The control vector is u = [tau1, tau2, tau3]^T
A = [0, 0, 0, 1, 0, 0;
    0, 0, 0, 0, 1, 0;
    0, 0, 0, 0, 0, 1;
    0, 0, 0, -11.6478, 0, 0;
    0, 35.8124, -0.2987, 0, -1.6947, 0.8804;
    0, -21.6222, -2.8616, 0, 0.8804, -8.6811];
B = [0, 0, 0;
    0, 0, 0;
    0, 0, 0;
    23.2956, 0, 0;
    0, 3.3894, -1.7609;
    0, -1.7609, 17.3622];
% Create the state space matrices for the actual model
% Controller doesn't know arm is picking up mass
A_true = [0, 0, 0, 1, 0, 0;
          0, 0, 0, 0, 1, 0;
          0, 0, 0, 0, 0, 1;
          0, 0, 0, -3.4688, 0, 0;
          0, 34.2957, -0.4095, 0, -1.0365, 0.6644;
          0, -24.2382, -1.9914, 0, 0.6644, -2.4739];
B_true = [0, 0, 0;
          0, 0, 0;
          0, 0, 0;
          6.9375, 0, 0;
          0, 2.0729, -1.3288;
          0, -1.3288, 4.9479];

% Actuator datasheet:
tau_s           = .1;                        % [s] first order time constant (chosen)
tauMax_Nm       = [10; 30; 15];              % [N*m] (chosen)
tauDotMax_Nmps  = [50; 150; 75];             % [N*m/s] (chosen)
ue              = [0; -0.2527; -2.9373];     % [N*m] holding torque
act.duMin       = -tauMax_Nm - ue;
act.duMax       =  tauMax_Nm - ue;
ue_true   = [0; -0.9095; -2.8426];           % [N*m] true holding torque

% Augmented Model
A_aug = [A, B; zeros(3,6), -eye(3)/tau_s];
B_aug = [zeros(6,3); eye(3)/tau_s];

A_true_aug = [A_true, B_true; zeros(3,6), -eye(3)/tau_s];
B_true_aug = [zeros(6,3); eye(3)/tau_s];

% All 3 joints are controlled to some setpoint
H = [1, 0, 0, 0, 0, 0, 0, 0, 0;
     0, 1, 0, 0, 0, 0, 0, 0, 0;
     0, 0, 1, 0, 0, 0, 0, 0, 0];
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
T_s = 0.05;
theta1Cmd_deg = 10;
theta2Cmd_deg = 20;
theta3Cmd_deg = 30;
theta1DotCmd_degps = 0;
theta2DotCmd_degps = 0;
theta3DotCmd_degps = 0;
tau1Cmd_Nm = 0;
tau2Cmd_Nm = 0;
tau3Cmd_Nm = 0;

% The values we are controlling
y_m = [theta1Cmd_deg;
       theta2Cmd_deg;
       theta3Cmd_deg];
% Plant is linearized in [rad]. Convert
y_m_rad = deg2rad(y_m);
x_k     = [pi/180 * x_k(1:6); x_k(7:9)];

Q = eye(9);
Q(1,1) = 245700; % theta1
Q(2,2) = 315900; % theta2
Q(3,3) = 33700; % theta3
Q(4,4) = 17; % theta1Dot
Q(5,5) = 2740; % theta2Dot
Q(6,6) = 4; % theta3Dot
Q(7,7) = 1140; % tau1
Q(8,8) = 605; % tau2
Q(9,9) = 415; % tau3

R = eye(3);
R(1,1) = 11; % tau1 command
R(2,2) = 230; % tau2 command
R(3,3) = 0.5; % tau3 command

% Integral weighting matrix 
% (p x p) - square, # of integrated/controlled outputs
Qi = eye(3);
Qi(1,1) = 1140;       % theta1 Error
Qi(2,2) = 1660;       % theta2 Error
Qi(3,3) = 167500;       % theta3 Error

% Control rate weighting matrix
% (m x m) - square, # of controls
S = eye(3);
S(1,1) = 0.5;
S(2,2) = 0.5;
S(3,3) = 15;

stepSize = 0.01;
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

    
jn = {'\theta_1', '\theta_2', '\theta_3'};
cmdStr = strjoin(arrayfun(@(j) sprintf('$%s = %.0f^\\circ$', jn{j}, y_m(j)), ...
                 1:3, 'UniformOutput', false), ', ');

mStr = cell(1, 3);
for j = 1:3
    m = trackMetrics(t, y(:,j), y(1,j), yStar(j));
    mStr{j} = sprintf(['$%s$: $T_{R(90\\%%)} = %.2f$ s, $T_{S(\\pm 2\\%%)} = %.2f$ s, ', ...
                       'OS $= %.1f\\%%$, $e_{ss} = %.2g^\\circ$'], ...
                      jn{j}, m.TR, m.TS, m.overshoot_pct, m.ss_err);
end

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

titleStr = [{sprintf('PI-CRW-NZSP (mismodeled mass): %s, $T = %.2f$ s, $\\tau_{act} = %.2f$ s', cmdStr, T_s, tau_s)}, ...
            mStr, {limStr}, {limMsg}];

plot3DOF(t, y, yStar, ue, tauMax_Nm, tauDotMax_Nmps, titleStr, 3, limFlag);
saveFigSVG(3, mfilename);

% print the trim the QPM produced
fprintf('\n===== PI-CRW-NZSP trim =====\n');
fprintf('theta*   [deg] = %9.3f %9.3f %9.3f\n', yStar(1:3));
fprintf('dTau*   [N*m]  = %9.3f %9.3f %9.3f\n', yStar(10:12));
fprintf('tau* abs [N*m] = %9.3f %9.3f %9.3f\n', yStar(10:12) + ue');

printModes(polesToModes(log(E)/T_s), sprintf('PI-CRW-NZSP Closed-Loop, T = %.2f s', T_s), tau_s);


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

function plot3DOF(t, y, yStar, ue, tauMax, tauDotMax, titleStr, figNum, limFlag)
% Same style as plotNZSP for the 3-DOF arm. Black dashed = QPM trim.
% y columns: 1-3 theta [deg] | 4-6 thetaDot [deg/s] | 7-9 dTau [N*m]
%            10-12 dTau_c [N*m] | 13-15 dTauDot [N*m/s]
    if limFlag, cFlag = [0.85 0 0]; else, cFlag = [0 0.5 0]; end   % red = limits exceeded
    figure(figNum); clf;
    sgtitle(titleStr, 'Interpreter', 'latex', 'FontSize', 10, 'Color', cFlag)

    % ---- joint angles (left column) with rise/settle markers ----
    for j = 1:3
        subplot(4,2,2*j-1); plot(t, y(:,j)); grid on; hold on
        s0 = y(1,j);  sf = yStar(j);
        yline(sf, 'k--');                                % trim
        yline(s0 + 0.90*(sf - s0), 'm--');               % 90% rise level
        yline(sf + 0.02*(sf - s0)*[-1 1], 'k:');         % +/-2% settling band
        ylabel(sprintf('$\\theta_%d$ [deg]', j))
    end

    % ---- joint torques (right column): absolute actual vs command vs trim ----
    for j = 1:3
        subplot(4,2,2*j); plot(t, y(:,6+j) + ue(j)); hold on
        stairs(t, y(:,9+j) + ue(j), '--');
        yline(yStar(9+j) + ue(j), 'k--');
        yline(tauMax(j)*[-1 1], 'r--', 'HandleVisibility', 'off');
        grid on; ylabel(sprintf('$\\tau_%d$ [N$\\cdot$m]', j))
        if j == 1, legend('actual', 'command', 'trim'); end
    end

    % ---- joint rates ----
    subplot(4,2,7); plot(t, y(:,4:6)); grid on
    ylabel('$\dot\theta$ [deg/s]'); xlabel('Time [s]')
    legend('$\dot\theta_1$', '$\dot\theta_2$', '$\dot\theta_3$')

    % ---- torque rates with limits ----
    subplot(4,2,8); h = plot(t, y(:,13:15)); grid on; hold on
    for j = 1:3
        yline(tauDotMax(j)*[-1 1], ':', 'Color', h(j).Color, 'HandleVisibility', 'off');
    end
    ylabel('$\dot\tau$ [N$\cdot$m/s]'); xlabel('Time [s]')
    legend('$\dot\tau_1$', '$\dot\tau_2$', '$\dot\tau_3$')
end

function m = trackMetrics(t, s, s0, sf)
% Rise/settling/overshoot for a signal s stepping from s0 toward sf.
    dS = sf - s0;
    if abs(dS) < eps
        m.TR = NaN; m.TS = NaN; m.overshoot_pct = NaN; m.ss_err = s(end) - sf;
        return
    end
    e = (s - s0) / dS;                           % normalized: 0 -> 1

    iR = find(e >= 0.90, 1, 'first');            % 90% of the step
    if isempty(iR), m.TR = NaN; else, m.TR = t(iR); end

    iS = find(abs(e - 1) > 0.02, 1, 'last');     % last time outside +/-2%
    if isempty(iS),        m.TS = 0;
    elseif iS == numel(t), m.TS = NaN;           % never settled in the sim window
    else,                  m.TS = t(iS+1);
    end

    m.overshoot_pct = max(0, max(e) - 1) * 100;
    m.ss_err = s(end) - sf;                      % deg, at tf
end
function modes = polesToModes(lam)
% Frequency, damping, and time constant for any set of s-plane eigenvalues.
    tol = 1e-9;
    [~, idx] = sort(real(lam), 'descend');   % slowest modes first
    lam = lam(idx);
    n = numel(lam);
    wn = abs(lam);  zeta = zeros(n,1);  tau = zeros(n,1);
    for i = 1:n
        if wn(i) < tol                       % pure integrator
            zeta(i) = NaN;  tau(i) = Inf;
        else
            zeta(i) = -real(lam(i)) / wn(i);
            tau(i)  = -1 / real(lam(i));
        end
    end
    modes = table(lam, wn, zeta, tau, ...
        'VariableNames', {'lambda','wn_rad_s','zeta','tau_s'});
end

function printModes(modes, titleStr, tau_act)
    fprintf('\n===== %s (actuator tau = %.2f s) =====\n', titleStr, tau_act);
    fprintf('%24s %12s %10s %12s\n', 'Eigenvalue', 'wn [rad/s]', 'zeta', 'tau [s]');
    for i = 1:height(modes)
        l = modes.lambda(i);
        fprintf('%11.4f %+11.4fj %12.4f %10.4f %12.4f\n', ...
            real(l), imag(l), modes.wn_rad_s(i), modes.zeta(i), modes.tau_s(i));
    end
end
function [limFlag, limMsg] = checkLimits(y, act, ue)
% Flags (does NOT enforce) actuator limit violations so the designer can
% tell whether the ideal, unconstrained simulation is physically achievable.
% y columns: 7-9 torque state, 10-12 torque command, 13-15 torque rate (perturbations)
    tauAct = abs(y(:,7:9)   + ue');                % total actual torque
    tauCmd = abs(y(:,10:12) + ue');                % total commanded torque
    pkTau  = max([tauAct; tauCmd], [], 1)';        % peak of either, per joint
    pkRate = max(abs(y(:,13:15)), [], 1)';         % peak torque rate, per joint
    overTau  = pkTau  > act.Tmax;
    overRate = pkRate > act.dTmax;
    limFlag  = any(overTau) || any(overRate);

    fprintf('\n===== Actuator limit check (not enforced) =====\n');
    for j = 1:3
        fprintf('Joint %d: |tau|max = %7.2f N*m (limit %g)%s | |tau_dot|max = %8.2f N*m/s (limit %g)%s\n', ...
            j, pkTau(j), act.Tmax(j), flagStr(overTau(j)), pkRate(j), act.dTmax(j), flagStr(overRate(j)));
    end

    if limFlag
        parts = {};
        for j = find(overTau)'
            parts{end+1} = sprintf('$|\\tau_%d| = %.1f > %g$', j, pkTau(j), act.Tmax(j)); %#ok<AGROW>
        end
        for j = find(overRate)'
            parts{end+1} = sprintf('$|\\dot\\tau_%d| = %.0f > %g$', j, pkRate(j), act.dTmax(j)); %#ok<AGROW>
        end
        limMsg = ['WARNING, limits exceeded (not physically achievable): ', strjoin(parts, ', ')];
        warning('Actuator limits exceeded: unconstrained result is not physically achievable.');
    else
        limMsg = 'All actuator torque and rate limits satisfied (physically consistent)';
        fprintf('All actuator limits satisfied: result is physically consistent.\n');
    end
end

function s = flagStr(tf)
    if tf, s = '  <-- EXCEEDED'; else, s = ''; end
end
function outFile = saveFigSVG(fig, name)
%SAVEFIGSVG Save a figure as a vector SVG in the repo's results folder.
%
%   saveFigSVG              saves the current figure as results/figure_N.svg
%   saveFigSVG(fig)         saves FIG (handle or figure number)
%   saveFigSVG(fig, name)   saves as results/<name>.svg
%
%   The results folder is found relative to this file
%   (<repo>/results), so it works from any working directory.

    if nargin < 1 || isempty(fig), fig = gcf; end
    if isnumeric(fig), fig = figure(fig); end

    if nargin < 2 || strlength(string(name)) == 0
        if ~isempty(fig.Name)
            name = fig.Name;
        else
            name = sprintf('figure_%d', fig.Number);
        end
    end
    name = regexprep(char(name), '\.svg$', '', 'ignorecase');
    name = regexprep(name, '[<>:"/\\|?*\s]+', '_');   % filename-safe

    repoRoot = fileparts(fileparts(mfilename('fullpath')));
    outDir   = fullfile(repoRoot, 'results');
    if ~isfolder(outDir), mkdir(outDir); end
    outFile  = fullfile(outDir, [name '.svg']);

    drawnow;
    set(fig, 'PaperPositionMode', 'auto');
    try
        print(fig, outFile, '-dsvg', '-vector');     % R2022b+
    catch
        print(fig, outFile, '-dsvg', '-painters');   % older releases
    end
    fprintf('Figure saved: %s\n', outFile);
end