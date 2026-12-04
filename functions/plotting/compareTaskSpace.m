function delta = compareTaskSpace(scriptA, scriptB, labelA, labelB, figNum)
%COMPARETASKSPACE Run two task-space controller scripts and plot the
%difference in hand position, (rho, theta1, z)_B - (rho, theta1, z)_A.
%
%   compareTaskSpace                     runs the three standard comparisons
%   delta = compareTaskSpace(A, B)       A, B: script names in "Task Space Controllers"
%   delta = compareTaskSpace(A, B, labelA, labelB, figNum)
%
%   Hand position is the script's dcyl (nonlinear forward kinematics),
%   relative to the pick pose: [drho (mm), theta1 (deg), dz (mm)].
%   Left column: both responses and the command.
%   Right column: the difference B - A.
%   Saved to results/task_space_comparisons/<A>_vs_<B>.svg.
%   Both scripts must use the same stepSize and tf_s.

    if nargin == 0
        compareTaskSpace('task_NZSP_3DOF', 'task_NZSP_3DOF_misModeledMass', ...
                         'NZSP', 'NZSP mis.', 20);
        compareTaskSpace('task_NZSP_3DOF', 'task_PI_NZSP_3DOF', ...
                         'NZSP', 'PI-NZSP', 21);
        compareTaskSpace('task_NZSP_3DOF_misModeledMass', 'task_PI_NZSP_3DOF_misModeledMass', ...
                         'NZSP mis.', 'PI-NZSP mis.', 22);
        return
    end
    if nargin < 3 || isempty(labelA), labelA = strrep(scriptA, '_', '\_'); end
    if nargin < 4 || isempty(labelB), labelB = strrep(scriptB, '_', '\_'); end
    if nargin < 5 || isempty(figNum), figNum = 20; end

    [tA, yA, cmd] = runScript(scriptA);
    [tB, yB]      = runScript(scriptB);
    assert(numel(tA) == numel(tB) && max(abs(tA - tB)) < 1e-9, 'compareTaskSpace:time', ...
           '%s and %s use different time vectors (check stepSize and tf_s).', scriptA, scriptB);
    delta = yB - yA;

    yLab = {'$\Delta\rho$ [mm]', '$\theta_1$ [deg]', '$\Delta z$ [mm]'};
    dLab = {'$\Delta\rho_B - \Delta\rho_A$ [mm]', '$\theta_{1,B} - \theta_{1,A}$ [deg]', ...
            '$\Delta z_B - \Delta z_A$ [mm]'};
    unit = {'mm', '^\circ', 'mm'};

    fig = figure(figNum); clf;
    for j = 1:3
        subplot(3,2,2*j-1); plot(tA, yA(:,j), 'LineWidth', 1.5); hold on
        plot(tB, yB(:,j), 'LineWidth', 1.5);
        yline(cmd(j), 'k--');
        grid on; ylabel(yLab{j}, 'Interpreter', 'latex')
        if j == 1
            legend(labelA, labelB, 'command', 'Interpreter', 'latex', 'Location', 'best');
            title('Hand position (nonlinear FK)', 'Interpreter', 'latex')
        end

        subplot(3,2,2*j); plot(tA, delta(:,j), 'k', 'LineWidth', 1.5); hold on
        yline(0, ':');
        grid on; ylabel(dLab{j}, 'Interpreter', 'latex')
        title(sprintf('final $%+.2f\\,%s$, max $|\\Delta| = %.2f\\,%s$', ...
              delta(end,j), unit{j}, max(abs(delta(:,j))), unit{j}), 'Interpreter', 'latex')
    end
    subplot(3,2,5); xlabel('Time [s]', 'Interpreter', 'latex')
    subplot(3,2,6); xlabel('Time [s]', 'Interpreter', 'latex')
    sgtitle(sprintf('Task-space difference: %s $-$ %s', labelB, labelA), 'Interpreter', 'latex')

    saveFigSVG(fig, [scriptA '_vs_' scriptB], 'task_space_comparisons');
end

function [t, yc, cmd] = runScript(name)
% Runs a task-space controller script in this workspace and returns its
% hand position dcyl = [drho (m), theta1 (rad), dz (m)] in mm, deg, mm,
% and the command y_m in the same units.
    t = []; dcyl = []; y_m = [];                     %#ok<NASGU> declared for the script to fill
    ctrlDir = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), ...
                       'Task Space Controllers');    % functions/plotting -> repo
    run(fullfile(ctrlDir, [name '.m']));
    scl = [1e3, 180/pi, 1e3];                        % m -> mm, rad -> deg, m -> mm
    yc  = dcyl .* scl;
    cmd = y_m(:).' .* scl;
end
