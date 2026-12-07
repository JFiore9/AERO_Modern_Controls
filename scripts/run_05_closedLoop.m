%% run_05_closedLoop
% Refreshes every MATLAB result the LaTeX report uses. Run this once after
% changing any controller, then upload the results folders to Overleaf.
%
% 1) Closed-loop characterization of the five joint-space and five
%    task-space controllers on the correctly modeled plant (pick pose).
%    Each controller file is run (which also refreshes its figure in
%    results/joint_space or results/task_space), then written to
%    results/closedLoop (joint) or results/closedLoopTask (task):
%      <tag>_state.tex     state and input vector definitions
%      <tag>_modes.tex     closed-loop poles and characteristics
%      <tag>_eigvec.tex    closed-loop eigenvectors
%      <tag>_weights.tex   weighting matrices (diagonals)
%      <tag>_gains.tex     LQ gain matrix K (transposed)
%      <tag>_response.pdf  the controller's simulation figure, vector PDF
% 2) The comparison figures (SVG + PDF), via compareJointSpace,
%    compareTaskSpace and compareJointAndTaskSpace, in
%    results/joint_space_comparisons, results/task_space_comparisons and
%    results/joint_and_task_comparisons.
%
% Paths are found from this file's location, so it runs from any folder.

clear; clc; close all;
repo = fileparts(fileparts(mfilename("fullpath")));    % scripts -> repo
addpath(repo);
startup_class;

fprintf("\n=========================================================\n");
fprintf("  run_05_closedLoop\n");
fprintf("=========================================================\n");

%            file suffix            kind            tag
ctrl = ["SDR_3DOF",          "SDR",          "SDR";
        "PI_SDR_3DOF",       "PI_SDR",       "PI_SDR";
        "NZSP_3DOF",         "NZSP",         "NZSP";
        "PI_NZSP_3DOF",      "PI_NZSP",      "PI_NZSP";
        "PI_CRW_NZSP_3DOF",  "PI_CRW_NZSP",  "PI_CRW_NZSP"];

%          folder                     file prefix  output folder     integrator-state names
spaces = {"Joint Space Controllers",  "joint_",    "closedLoop",     compose("\\xi_%d", 1:3);
          "Task Space Controllers",   "task_",     "closedLoopTask", ["\xi_\rho", "\xi_{\theta_1}", "\xi_z"]};

summary = table('Size', [0 5], ...
    'VariableTypes', ["string","double","double","double","logical"], ...
    'VariableNames', ["controller","states","maxAbsZ","slowestTau_s","stable"]);

for s = 1:size(spaces,1)
    [ctrlDir, prefix, outName, xiTex] = deal(fullfile(repo, spaces{s,1}), spaces{s,2}, spaces{s,3}, spaces{s,4});
    outDir = fullfile(repo, "results", outName);
    if ~isfolder(outDir), mkdir(outDir); end

    for k = 1:size(ctrl,1)
        [file, kind, tag] = deal(prefix + ctrl(k,1), ctrl(k,2), ctrl(k,3));
        fprintf("\n--- %s ------------------------------------------\n", file);

        W = runAndCollect(fullfile(ctrlDir, file + ".m"));
        R = closedLoopAnalysis(W, kind, Verbose=true, XiTex=xiTex);
        writeClosedLoopTex(R, tag, outDir);

        % Simulation figure (the controller files draw it in figure 3)
        fig = figure(3);
        for ax = findall(fig, "Type", "axes").'
            ax.Toolbar.Visible = "off";
        end
        pdfFile = fullfile(outDir, tag + "_response.pdf");
        exportgraphics(fig, pdfFile, ContentType="vector");
        fprintf("  wrote %s/%s_{state,modes,eigvec,weights,gains}.tex and %s_response.pdf\n", outName, tag, tag);

        summary(end+1,:) = {file, R.n, R.maxAbsZ, max(R.tau(abs(R.z) > 0)), R.stable}; %#ok<SAGROW>
        close all
    end
end

% ---- Comparison figures (each writes .svg and .pdf) ----------------------
compareJointSpace;
compareTaskSpace;
compareJointAndTaskSpace;
close all

fprintf("\n--- Summary ---------------------------------------------\n");
disp(summary);
fprintf("Outputs in results/closedLoop, closedLoopTask and the *_comparisons folders\n\n");

% -------------------------------------------------------------------------
function W__ = runAndCollect(scriptPath__)
% Runs a controller script in this function's workspace (the script starts
% with "clear", which only clears this workspace) and returns every
% variable it leaves behind as fields of a struct.
    run(scriptPath__);
    names__ = who;
    W__ = struct();
    for i__ = 1:numel(names__)
        W__.(names__{i__}) = eval(names__{i__});
    end
end
