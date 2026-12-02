function plot3DOF(t, y, yStar, ue, tauMax, tauDotMax, titleStr, figNum, limFlag, ts)
% Same style as plotNZSP for the 3-DOF arm. Black dashed = QPM trim / target.
% y columns: 1-3 theta [deg] | 4-6 thetaDot [deg/s] | 7-9 dTau [N*m]
%            10-12 dTau_c [N*m] | 13-15 dTauDot [N*m/s]
%
% ts (optional) switches the left column to task space:
%   ts.dp       - (N x 3) end-effector displacement [m], from taskPos3DOF
%   ts.dpTarget - (3x1) commanded displacement y_m [m]
%   ts.band     - settling half-width [m]
% Omit ts for the original joint-space plot.
    taskSpace = nargin >= 10 && ~isempty(ts);
    if limFlag, cFlag = [0.85 0 0]; else, cFlag = [0 0.5 0]; end   % red = limits exceeded
    figure(figNum); clf;
    sgtitle(titleStr, 'Interpreter', 'latex', 'FontSize', 10, 'Color', cFlag)

    if taskSpace
        % ---- end-effector position (left column), fixed settling band ----
        ax = 'xyz';
        for j = 1:3
            subplot(4,2,2*j-1); plot(t, 1e3*ts.dp(:,j)); grid on; hold on
            sf = 1e3*ts.dpTarget(j);
            yline(sf, 'k--');                                % target
            yline(sf + 1e3*ts.band*[-1 1], 'k:');            % +/-band
            ylabel(sprintf('$\\Delta %s$ [mm]', ax(j)))
        end
    else
        % ---- joint angles (left column) with rise/settle markers ----
        for j = 1:3
            subplot(4,2,2*j-1); plot(t, y(:,j)); grid on; hold on
            s0 = y(1,j);  sf = yStar(j);
            yline(sf, 'k--');                                % trim
            yline(s0 + 0.90*(sf - s0), 'm--');               % 90% rise level
            yline(sf + 0.02*(sf - s0)*[-1 1], 'k:');         % +/-2% settling band
            ylabel(sprintf('$\\theta_%d$ [deg]', j))
        end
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

    % ---- bottom left: joint angles in task space, joint rates otherwise ----
    subplot(4,2,7);
    if taskSpace
        h = plot(t, y(:,1:3)); grid on; hold on
        for j = 1:3
            yline(yStar(j), '--', 'Color', h(j).Color, 'HandleVisibility', 'off');
        end
        ylabel('$\delta\theta$ [deg]'); xlabel('Time [s]')
        legend('$\theta_1$', '$\theta_2$', '$\theta_3$')
    else
        plot(t, y(:,4:6)); grid on
        ylabel('$\dot\theta$ [deg/s]'); xlabel('Time [s]')
        legend('$\dot\theta_1$', '$\dot\theta_2$', '$\dot\theta_3$')
    end

    % ---- torque rates with limits ----
    subplot(4,2,8); h = plot(t, y(:,13:15)); grid on; hold on
    for j = 1:3
        yline(tauDotMax(j)*[-1 1], ':', 'Color', h(j).Color, 'HandleVisibility', 'off');
    end
    ylabel('$\dot\tau$ [N$\cdot$m/s]'); xlabel('Time [s]')
    legend('$\dot\tau_1$', '$\dot\tau_2$', '$\dot\tau_3$')
end
