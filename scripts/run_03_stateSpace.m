%% run_03_stateSpace
% Build and characterize the linearized state-space model of the 3-DOF arm.
%
% This is Checkpoint 1 redone for the reduced system. Produces:
%   (a) numerical A, B, Cy, Dy at the nominal pose
%   (b) eigenvalues, eigenvectors, wn, zeta, tau, stability verdict
%   (c) controllability and observability
%   (d) modal decomposition
%   plus a three-pose comparison table.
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

poses  = [L.poseSel.qNominal; L.poseSel.qLowStiff; L.poseSel.qHighStiff];
labels = ["Nominal"; "Low stiffness"; "High stiffness"];
nP = size(poses,1);

%% ------------------------------------------------------------------
%  (a) Build the model at the nominal pose
%  ------------------------------------------------------------------
q0 = poses(1,:);
[sys, info] = arm3StateSpace(q0, p, Name="arm3 nominal");

fprintf("\n--- (a) Model at the nominal pose ----------------------\n");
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
          0 0 0     -11.6478   0       0;
          0 35.8124 -0.2987    0    -1.6947  0.8804;
          0 -21.6222 -2.8616   0     0.8804 -8.6811];

B_ref = [ 0 0 0; 0 0 0; 0 0 0;
         23.2956  0       0;
          0       3.3894 -1.7609;
          0      -1.7609 17.3622];

errA = max(abs(sys.A(:) - A_ref(:)));
errB = max(abs(sys.B(:) - B_ref(:)));
fprintf("\nCross-check vs problem definition Sec. 9.4:\n");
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
%  (d) Modal decomposition
%  ------------------------------------------------------------------
R = modalDecomposition(sys, Verbose=true);

fprintf("\nBm (control effect per mode):\n");
disp(round(R.Bm, 4));

%% ------------------------------------------------------------------
%  Three-pose comparison
%  ------------------------------------------------------------------
fprintf("\n--- Three-pose comparison ------------------------------\n");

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
xlabel("Re(\lambda)  [1/s]"); ylabel("Im(\lambda)  [1/s]");
title("Open-loop eigenvalues, three linearization poses");
legend(Location="best"); axis equal;

if ~isfolder("results"), mkdir("results"); end
exportgraphics(fig, fullfile("results","poles_three_poses.png"), Resolution=200);
fprintf("\nFigure written to results/poles_three_poses.png\n");

%% ------------------------------------------------------------------
save(fullfile("results","stateSpace.mat"), "sys", "info", "res", "R", ...
     "sysAll", "poses", "labels", "p");
fprintf("Saved to results/stateSpace.mat\n\n");
