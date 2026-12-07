function delta = compareJointAndTaskSpace(name, label, figNum)
%COMPAREJOINTANDTASKSPACE Run the joint-space and task-space versions of one
%controller on the correctly modeled plant and plot the difference in joint
%position, theta_task - theta_joint.
%
%   compareJointAndTaskSpace                   runs all five controllers
%   delta = compareJointAndTaskSpace(name)     name: e.g. 'NZSP_3DOF', which runs
%                                              joint_NZSP_3DOF and task_NZSP_3DOF
%   delta = compareJointAndTaskSpace(name, label, figNum)
%
%   Left column: both joint-angle responses and the commanded angle.
%   Right column: the difference theta_task - theta_joint [deg].
%   Saved to results/joint_and_task_comparisons/joint_<name>_vs_task_<name>.svg.
%   Both scripts must use the same stepSize and tf_s.

    if nargin == 0
        compareJointAndTaskSpace('SDR_3DOF',         'SDR',         30);
        compareJointAndTaskSpace('PI_SDR_3DOF',      'PI-SDR',      31);
        compareJointAndTaskSpace('NZSP_3DOF',        'NZSP',        32);
        compareJointAndTaskSpace('PI_NZSP_3DOF',     'PI-NZSP',     33);
        compareJointAndTaskSpace('PI_CRW_NZSP_3DOF', 'PI-CRW-NZSP', 34);
        return
    end
    if nargin < 2 || isempty(label),  label  = strrep(name, '_', '\_'); end
    if nargin < 3 || isempty(figNum), figNum = 30; end

    scriptA = ['joint_' name];
    scriptB = ['task_'  name];
    labelA  = ['Joint ' label];
    labelB  = ['Task '  label];

    [tA, thA, cmd] = runScript('Joint Space Controllers', scriptA);
    [tB, thB]      = runScript('Task Space Controllers',  scriptB);
    assert(numel(tA) == numel(tB) && max(abs(tA - tB)) < 1e-9, 'compareJointAndTaskSpace:time', ...
           '%s and %s use different time vectors (check stepSize and tf_s).', scriptA, scriptB);
    delta = thB - thA;

    fig = figure(figNum); clf;
    for j = 1:3
        subplot(3,2,2*j-1); plot(tA, thA(:,j), 'LineWidth', 1.5); hold on
        plot(tB, thB(:,j), 'LineWidth', 1.5);
        yline(cmd(j), 'k--');
        grid on; ylabel(sprintf('$\\theta_%d$ [deg]', j), 'Interpreter', 'latex')
        if j == 1
            legend(labelA, labelB, 'command', 'Interpreter', 'latex', 'Location', 'best');
            title('Joint angle', 'Interpreter', 'latex')
        end

        subplot(3,2,2*j); plot(tA, delta(:,j), 'k', 'LineWidth', 1.5); hold on
        yline(0, ':');
        grid on; ylabel(sprintf('$\\Delta\\theta_%d$ [deg]', j), 'Interpreter', 'latex')
        title(sprintf('final $%+.2f^\\circ$, max $|\\Delta| = %.2f^\\circ$', ...
              delta(end,j), max(abs(delta(:,j)))), 'Interpreter', 'latex')
    end
    subplot(3,2,5); xlabel('Time [s]', 'Interpreter', 'latex')
    subplot(3,2,6); xlabel('Time [s]', 'Interpreter', 'latex')
    sgtitle(sprintf('Task-space vs joint-space difference: %s $-$ %s', labelB, labelA), 'Interpreter', 'latex')

    saveFigSVG(fig, [scriptA '_vs_' scriptB], 'joint_and_task_comparisons');
end

function [t, th, cmd] = runScript(folder, name)
% Runs a controller script in this workspace and returns its joint angles.
% y columns 1-3 are theta [deg]; yStar(1:3) is the commanded (trim) angle.
    t = []; y = []; yStar = [];                     %#ok<NASGU> declared for the script to fill
    ctrlDir = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), ...
                       folder);                     % functions/plotting -> repo
    run(fullfile(ctrlDir, [name '.m']));
    th  = y(:,1:3);
    cmd = yStar(1:3);
end
