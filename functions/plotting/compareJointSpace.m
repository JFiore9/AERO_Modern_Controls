function delta = compareJointSpace(scriptA, scriptB, labelA, labelB, figNum)
%COMPAREJOINTSPACE Run two joint-space controller scripts and plot the
%difference in joint position, theta_B - theta_A.
%
%   compareJointSpace                     runs the three standard comparisons
%   delta = compareJointSpace(A, B)       A, B: script names in "Joint Space Controllers"
%   delta = compareJointSpace(A, B, labelA, labelB, figNum)
%
%   Left column: both joint-angle responses and the commanded angle.
%   Right column: the difference theta_B - theta_A [deg].
%   Saved to results/joint_space_comparisons/<A>_vs_<B>.svg.
%   Both scripts must use the same stepSize and tf_s.

    if nargin == 0
        compareJointSpace('joint_NZSP_3DOF', 'joint_NZSP_3DOF_misModeledMass', ...
                          'NZSP', 'NZSP mis.', 10);
        compareJointSpace('joint_NZSP_3DOF', 'joint_PI_NZSP_3DOF', ...
                          'NZSP', 'PI-NZSP', 11);
        compareJointSpace('joint_NZSP_3DOF_misModeledMass', 'joint_PI_NZSP_3DOF_misModeledMass', ...
                          'NZSP mis.', 'PI-NZSP mis.', 12);
        return
    end
    if nargin < 3 || isempty(labelA), labelA = strrep(scriptA, '_', '\_'); end
    if nargin < 4 || isempty(labelB), labelB = strrep(scriptB, '_', '\_'); end
    if nargin < 5 || isempty(figNum), figNum = 10; end

    [tA, thA, cmd] = runScript(scriptA);
    [tB, thB]      = runScript(scriptB);
    assert(numel(tA) == numel(tB) && max(abs(tA - tB)) < 1e-9, 'compareJointSpace:time', ...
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
    sgtitle(sprintf('Joint-space difference: %s $-$ %s', labelB, labelA), 'Interpreter', 'latex')

    saveFigSVG(fig, [scriptA '_vs_' scriptB], 'joint_space_comparisons');
end

function [t, th, cmd] = runScript(name)
% Runs a controller script in this workspace and returns its joint angles.
% y columns 1-3 are theta [deg]; yStar(1:3) is the commanded (trim) angle.
    t = []; y = []; yStar = [];                     %#ok<NASGU> declared for the script to fill
    ctrlDir = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), ...
                       'Joint Space Controllers');   % functions/plotting -> repo
    run(fullfile(ctrlDir, [name '.m']));
    th  = y(:,1:3);
    cmd = yStar(1:3);
end
