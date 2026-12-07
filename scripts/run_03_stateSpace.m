%% run_03_stateSpace
% Build and characterize the linearized state-space model of the 3-DOF arm.
%
% This is Checkpoint 1 redone for the reduced system. Produces:
%   (a) numerical A, B, Cy, Dy at the pick pose
%   (b) eigenvalues, eigenvectors, wn, zeta, tau, stability verdict
%   (c) controllability and observability
%   (d) modal decomposition
%   plus the open-loop eigenvalue plot at the pick pose.
%
% Prerequisites: run_01_validateDynamics and run_02_poseSweep.

clear; clc; close all;
startup_class;

fprintf("\n=========================================================\n");
fprintf("  run_03_stateSpace\n");
fprintf("=========================================================\n");

selFile = fullfile("results","poseSelection.mat");
assert(isfile(selFile), ...
    "Pose selection not found. Run run_02_poseSweep first.");
L = load(selFile);
p = L.poseSel.params;

poses  = [0, 0.122803, -1.236478];   % pick pose [rad]: hand at rho = 0.45 m, z = 0.10 m
labels = "Pick pose";
nP = size(poses,1);

%% ------------------------------------------------------------------
%  (a) Build the model at the pick pose
%  ------------------------------------------------------------------
q0 = poses(1,:);
[sys, info] = arm3StateSpace(q0, p, Name="arm3 pick pose");

fprintf("\n--- (a) Model at the pick pose -------------------------\n");
fprintf("  q0 = [%+.6f %+.6f %+.6f] rad\n", q0);
fprintf("  states %d, inputs %d, outputs %d\n", ...
        size(sys.A,1), size(sys.B,2), size(sys.C,1));

format short g
fprintf("\nM(q0) =\n");   disp(round(info.M, 6));
fprintf("Kg(q0) =\n");    disp(round(info.Kg, 6));
fprintf("Dv =\n");        disp(round(info.Dv, 6));
fprintf("trim torque ue = G(q0) = [%+.4f %+.4f %+.4f] N*m   (norm %.4f)\n", ...
        info.ue, norm(info.ue));

fprintf("\nA =\n");  disp(round(sys.A, 4));
fprintf("B =\n");    disp(round(sys.B, 4));
fprintf("Cy = I_6,  Dy = 0_(6x3)\n");

%% ------------------------------------------------------------------
%  Cross-check against the values recorded in the problem definition
%  ------------------------------------------------------------------
A_ref = [ 0 0 0        1       0       0;
          0 0 0        0       1       0;
          0 0 0        0       0       1;
          0 0 0      -1.2227   0       0;
          0   9.2708   4.6735  0    -1.7079   2.5928;
          0 -57.5086 -50.5296  0     2.5928 -12.1597];

B_ref = [ 0 0 0; 0 0 0; 0 0 0;
          2.4454  0       0;
          0       3.4158 -5.1855;
          0      -5.1855 24.3195];

errA = max(abs(sys.A(:) - A_ref(:)));
errB = max(abs(sys.B(:) - B_ref(:)));
fprintf("\nCross-check vs problem definition Sec. 9.5 (pick pose):\n");
fprintf("  max |A - A_ref| = %.2e   max |B - B_ref| = %.2e\n", errA, errB);
if errA < 5e-4 && errB < 5e-4
    fprintf("  [PASS] matrices agree to the 4 decimals recorded.\n");
else
    fprintf("  [FAIL] matrices disagree -- update the document.\n");
end

%% ------------------------------------------------------------------
%  (b) and (c) Open-loop characterization
%  ------------------------------------------------------------------
res = analyzeOpenLoop(sys, info, Verbose=true);

%% ------------------------------------------------------------------
%  Eigenvectors
%  ------------------------------------------------------------------
[V, Lam] = eig(sys.A);
lam = diag(Lam);
Vn  = V ./ vecnorm(V);
n   = info.n;

posFrac = vecnorm(Vn(1:n,     :)).';
velFrac = vecnorm(Vn(n+1:end, :)).';
[~, domState] = max(abs(Vn), [], 1);

fprintf("\n--- Eigenvector structure ------------------------------\n");
domName = string(sys.StateName(domState));
disp(table((1:2*n).', lam, posFrac, velFrac, domName(:), ...
     VariableNames=["mode","eigenvalue","posFrac","velFrac","dominantState"]));

%% ------------------------------------------------------------------
%  Modes table -> LaTeX (results/openLoopModes_pickPose.tex)
%  ------------------------------------------------------------------
% Writes only the tabular block; \input it inside a table environment.
% Complex pairs share one row; NaN entries (undefined) print as --.
T = sortrows(res.poleTable, "pole", "descend", ComparisonMethod="real");
jointName = ["base yaw $\theta_1$", "shoulder $\theta_2$", "elbow $\theta_3$"];
texFile = fullfile("results", "openLoopModes_pickPose.tex");
fid = fopen(texFile, "w");
fprintf(fid, '\\begin{tabular}{rrrrll}\n\\hline\n');
fprintf(fid, '$\\lambda$ [1/s] & $\\omega_n$ [rad/s] & $\\zeta$ & $\\tau$ [s] & Type & Dominant joint \\\\\n\\hline\n');
fmt = @(x) string(sprintf('%.4f', x));
for k = 1:height(T)
    lamk = T.pole(k);
    if imag(lamk) < -1e-9, continue, end              % conjugate printed with its pair
    if abs(imag(lamk)) > 1e-9
        lamStr = sprintf('$%.4f \\pm %.4fj$', real(lamk), imag(lamk));
    else
        lamStr = sprintf('$%+.4f$', real(lamk));
    end
    vals = [T.wn_rad_s(k), T.zeta(k), T.tau_s(k)];
    cells = strings(1,3);
    for c = 1:3
        if isnan(vals(c)), cells(c) = "--"; else, cells(c) = fmt(vals(c)); end
    end
    [~, iv] = min(abs(lam - lamk));                   % matching eigenvector
    [~, jd] = max(abs(Vn(1:n, iv)));                  % largest joint-angle component
    fprintf(fid, '%s & %s & %s & %s & %s & %s \\\\\n', lamStr, cells(1), cells(2), ...
            cells(3), T.mode(k), jointName(jd));
end
fprintf(fid, '\\hline\n\\end{tabular}\n');
fclose(fid);
fprintf("Modes table written to %s\n", texFile);

% Eigenvector table -> LaTeX (results/openLoopEigenvectors_pickPose.tex)
% Columns are modes, in the same order as the modes table; rows are states.
% Each vector is scaled so its largest entry is exactly 1 (this also removes
% the arbitrary complex phase). Complex pairs: only the +j member is shown.
[~, ordE] = sort(real(lam), "descend");
keep = ordE(imag(lam(ordE)) >= -1e-9);
stateTex = [compose("$\\theta_%d$", (1:n).'); compose("$\\dot\\theta_%d$", (1:n).')];
cfmt = @(c) cplxTex(c);
evFile = fullfile("results", "openLoopEigenvectors_pickPose.tex");
fid = fopen(evFile, "w");
fprintf(fid, '\\begin{tabular}{l%s}\n\\hline\n', repmat('r', 1, numel(keep)));
hdr = strings(1, numel(keep));
for c = 1:numel(keep)
    lk = lam(keep(c));
    if abs(imag(lk)) > 1e-9
        hdr(c) = sprintf('$%.3f \\pm %.3fj$', real(lk), imag(lk));
    else
        hdr(c) = sprintf('$%+.3f$', real(lk));
    end
end
fprintf(fid, 'State & %s \\\\\n\\hline\n', strjoin(hdr, ' & '));
Vk = V(:, keep);
for c = 1:numel(keep)
    [~, im] = max(abs(Vk(:, c)));
    Vk(:, c) = Vk(:, c) / Vk(im, c);                 % largest entry -> 1
end
for r = 1:2*n
    row = strings(1, numel(keep));
    for c = 1:numel(keep), row(c) = cfmt(Vk(r, c)); end
    fprintf(fid, '%s & %s \\\\\n', stateTex(r), strjoin(row, ' & '));
end
fprintf(fid, '\\hline\n\\end{tabular}\n');
fclose(fid);
fprintf("Eigenvector table written to %s\n", evFile);

%% ------------------------------------------------------------------
%  (d) Modal decomposition
%  ------------------------------------------------------------------
R = modalDecomposition(sys, Verbose=true);

fprintf("\nBm (control effect per mode):\n");
disp(round(R.Bm, 4));

%% ------------------------------------------------------------------
%  Pick-pose eigenvalues
%  ------------------------------------------------------------------
fprintf("\n--- Pick-pose eigenvalues ------------------------------\n");

EV   = zeros(nP, 2*n);
unst = zeros(nP,1);
sysAll = cell(nP,1);

for k = 1:nP
    [sk, ik] = arm3StateSpace(poses(k,:), p, Name=char(labels(k)));
    sysAll{k} = sk;
    ev = eig(sk.A);
    [~, ord] = sort(real(ev), "descend");
    EV(k,:)  = ev(ord).';
    unst(k)  = nnz(real(ev) > 1e-9);

    fprintf("\n%s   q = [%+.4f %+.4f %+.4f]\n", labels(k), poses(k,:));
    if any(abs(imag(EV(k,:))) > 1e-9)
        evStr = compose("%+.4f%+.4fj", [real(EV(k,:)).', imag(EV(k,:)).']);
    else
        evStr = compose("%+.4f", real(EV(k,:)).');
    end
    fprintf("  eig(A) = %s\n", strjoin(evStr, "   "));
    fprintf("  RHP poles: %d   cond(M) = %.3e   ||ue|| = %.4f N*m\n", ...
            unst(k), ik.condM, norm(ik.ue));
end

%% ------------------------------------------------------------------
%  Pole-zero map
%  ------------------------------------------------------------------
fig = figure(Position=[100 100 700 520], Color="w"); hold on; grid on;
mks = ["o","s","^"];
for k = 1:nP
    ev = EV(k,:);
    plot(real(ev), imag(ev), mks(k), MarkerSize=9, LineWidth=1.4, ...
         DisplayName=labels(k));
end
xline(0, "k--", HandleVisibility="off");
xlabel("Re($\lambda$)  [1/s]", Interpreter="latex"); ylabel("Im($\lambda$)  [1/s]", Interpreter="latex");
title("Open-loop eigenvalues at the pick pose (no actuator dynamics)");
legend(Location="best"); axis equal;
ax = gca; ax.Toolbar.Visible = "off";   % keep the axes toolbar out of the exported image

if ~isfolder("results"), mkdir("results"); end
exportgraphics(fig, fullfile("results","poles_pickPose_continuous.png"), Resolution=200);
fprintf("\nFigure written to results/poles_pickPose_continuous.png\n");

%% ------------------------------------------------------------------
save(fullfile("results","stateSpace.mat"), "sys", "info", "res", "R", ...
     "sysAll", "poses", "labels", "p");
fprintf("Saved to results/stateSpace.mat\n\n");

function s = cplxTex(c)
% Format one eigenvector entry for LaTeX: real, or a +/- bj, zeros as 0.
    if abs(c) < 5e-4, s = "$0$"; return, end
    if abs(imag(c)) < 5e-4
        s = string(sprintf('$%.3f$', real(c)));
    else
        sg = '+'; if imag(c) < 0, sg = '-'; end
        s = string(sprintf('$%.3f %s %.3fj$', real(c), sg, abs(imag(c))));
    end
end
