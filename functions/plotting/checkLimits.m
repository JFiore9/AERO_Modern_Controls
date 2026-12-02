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
