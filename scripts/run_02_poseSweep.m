%% run_02_poseSweep
% Select the linearization poses for the 3-DOF arm.
%
% Sweeps (theta2, theta3) over the joint limits, computes gravity
% stiffness and Jacobian conditioning at every point, and selects three
% poses by three different objectives on the same sweep. Produces the
% contour figure for Section 10 of the problem definition.
%
% Prerequisite: run_01_validateDynamics must pass first.

clear; clc; close all;
startup_class;

fprintf("\n=========================================================\n");
fprintf("  run_02_poseSweep\n");
fprintf("=========================================================\n");

p = arm3Params();

%% ------------------------------------------------------------------
%  Sanity: analytic Kg against central differences
%  ------------------------------------------------------------------
qTest = [0.4, 0.6, -0.9];
[~, fdErr] = arm3GravityJacobian(qTest, p, Verify=true);
fprintf("\nKg analytic vs finite difference: rel err = %.3e\n", fdErr);
assert(fdErr < 1e-6, "Kg: analytic and finite-difference forms disagree.");

% Jacobian determinant against the closed form
[J, ~, dJ] = arm3Jacobian(qTest, p);
fprintf("det(J): numeric %.6e   closed form %.6e   err = %.3e\n", ...
        det(J), dJ, abs(det(J) - dJ));
assert(abs(det(J) - dJ) < 1e-12, "arm3Jacobian: det closed form disagrees.");

%% ------------------------------------------------------------------
%  Sweep
%  ------------------------------------------------------------------
S = selectLinearizationPose(p, nGrid=141, SigmaFloor=0.25, MinHeight=0.05);

fprintf("\nSweep over theta2 x theta3, %dx%d grid\n", size(S.TH2));
fprintf("  ||Kg||   range: [%.4f, %.4f]  N*m/rad\n", min(S.normKg(:)), max(S.normKg(:)));
fprintf("  sigma_min range: [%.4f, %.4f]  m/rad\n", min(S.sigMin(:)), max(S.sigMin(:)));
fprintf("  z_E      range: [%.4f, %.4f]  m\n", min(S.height(:)), max(S.height(:)));
fprintf("  sigma floor: %.4f   height floor: %.3f m\n", S.sigFloorAbs, S.minHeight);
fprintf("  feasible fraction of grid: %.1f%%\n", 100*mean(S.feasible(:)));

%% ------------------------------------------------------------------
%  Characterize the three selected poses
%  ------------------------------------------------------------------
poses  = [S.qNominal; S.qLowStiff; S.qHighStiff];
labels = ["Nominal (pose 1)"; "Low stiffness (pose 2)"; "High stiffness (pose 3)"];

nP = size(poses,1);
kgN   = zeros(nP,1);  sgN = zeros(nP,1);  gN = zeros(nP,1);
rVal  = zeros(nP,1);  wn  = zeros(nP,3);  rhoE = zeros(nP,1);

fprintf("\n--- Selected poses -------------------------------------\n");
for k = 1:nP
    q = poses(k,:);

    Kg = arm3GravityJacobian(q, p);
    M  = arm3MassMatrix(q, p);
    [Jk, pE] = arm3Jacobian(q, p);

    kgN(k)  = norm(Kg, "fro");
    sgN(k)  = min(svd(Jk));
    gN(k)   = norm(arm3Gravity(q, p));
    rhoE(k) = hypot(pE(1), pE(2));

    % Undamped natural frequencies from the generalized eigenproblem
    % Kg*v = w^2*M*v. Negative eigenvalues indicate an unstable direction;
    % reported as negative to keep that visible.
    ev = sort(real(eig(M \ Kg)));
    wn(k,:) = sign(ev).' .* sqrt(abs(ev)).';

    rVal(k) = linearizationValidityRadius(q, p, Tol=0.10);

    fprintf("\n%s\n", labels(k));
    fprintf("  q    = [%+7.4f %+7.4f %+7.4f] rad\n", q);
    fprintf("  pE   = [%+7.4f %+7.4f %+7.4f] m   (reach rho = %.4f)\n", pE, rhoE(k));
    fprintf("  ||Kg||      = %8.4f N*m/rad\n", kgN(k));
    fprintf("  sigma_min(J)= %8.4f m/rad   det(J) = %+.4e\n", sgN(k), det(Jk));
    fprintf("  ||G||       = %8.4f N*m   (holding torque)\n", gN(k));
    fprintf("  signed wn   = [%+7.4f %+7.4f %+7.4f] rad/s\n", wn(k,:));
    fprintf("  validity radius (10%% err) = %.4f rad (%.1f deg)\n", ...
            rVal(k), rad2deg(rVal(k)));
    if any(wn(k,:) < -1e-9)
        fprintf("  >> UNSTABLE: Kg has a negative eigenvalue (inverted-pendulum mode).\n");
    end
end

%% ------------------------------------------------------------------
%  Summary table
%  ------------------------------------------------------------------
poseTable = table(labels, poses(:,2), poses(:,3), kgN, sgN, gN, rhoE, rVal, ...
    VariableNames = ["pose","theta2_rad","theta3_rad","normKg", ...
                     "sigMinJ","normG","reach_m","validRad_rad"]);
fprintf("\n");
disp(poseTable);

%% ------------------------------------------------------------------
%  Contour figure
%  ------------------------------------------------------------------
fig = figure(Position=[80 80 1500 430], Color="w");
tl  = tiledlayout(1, 3, TileSpacing="compact", Padding="compact");

mk = @() plotPoses(poses);

nexttile;
contourf(S.TH2, S.TH3, S.normKg, 20, LineColor="none"); hold on;
mk(); colorbar; axis square;
xlabel("\theta_2 [rad]"); ylabel("\theta_3 [rad]");
title("Gravity stiffness  ||K_g||_F   [N\cdotm/rad]");

nexttile;
contourf(S.TH2, S.TH3, S.sigMin, 20, LineColor="none"); hold on;
contour(S.TH2, S.TH3, S.sigMin, [S.sigFloorAbs S.sigFloorAbs], ...
        LineColor="w", LineWidth=1.5);
mk(); colorbar; axis square;
xlabel("\theta_2 [rad]"); ylabel("\theta_3 [rad]");
title("Conditioning  \sigma_{min}(J)   [m/rad]   (white = floor)");

nexttile;
contourf(S.TH2, S.TH3, S.score, 20, LineColor="none"); hold on;
mk(); colorbar; axis square;
xlabel("\theta_2 [rad]"); ylabel("\theta_3 [rad]");
title("Normalized product   (blank = below floor)");

title(tl, "Linearization pose selection", FontWeight="bold");
legend(Location="southoutside", Orientation="horizontal");

if ~isfolder("results"), mkdir("results"); end
exportgraphics(fig, fullfile("results","pose_sweep.png"), Resolution=200);
fprintf("\nFigure written to results/pose_sweep.png\n");

%% ------------------------------------------------------------------
%  Persist the selection for downstream scripts
%  ------------------------------------------------------------------
poseSel = struct("qNominal", S.qNominal, ...
                 "qLowStiff", S.qLowStiff, ...
                 "qHighStiff", S.qHighStiff, ...
                 "table", poseTable, ...
                 "params", p);
save(fullfile("results","poseSelection.mat"), "poseSel");
fprintf("Selection saved to results/poseSelection.mat\n\n");

%% ------------------------------------------------------------------
function plotPoses(poses)
    mks = ["o","s","^"];
    nms = ["nominal","low K_g","high K_g"];
    for k = 1:size(poses,1)
        plot(poses(k,2), poses(k,3), mks(k), ...
             MarkerSize=9, MarkerFaceColor="w", MarkerEdgeColor="k", ...
             LineWidth=1.5, DisplayName=nms(k));
    end
end
