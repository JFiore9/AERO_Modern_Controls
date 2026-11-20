%% run_01_validateDynamics
% Cross-validate the hand-derived dynamics against an independently
% constructed numerical model.
%
% Tests V1-V5 from the problem definition, Section 11. The hand-derived
% functions (arm3MassMatrix, arm3Gravity, arm3Coriolis) and the
% rigidBodyTree model (buildArm3Tree) compute the same physical quantities
% by completely different routes. Agreement validates the algebra and the
% tree construction simultaneously; disagreement localizes the error.
%
% NOTHING ELSE SHOULD BE BUILT UNTIL THIS SCRIPT PASSES. A sign error in
% M(q) or G(q) propagates silently into every eigenvalue downstream.
%
% DIAGNOSTIC HINT: if V1 passes but V2 fails, the joint-axis sign in
% buildArm3Tree is wrong. Kinetic energy is quadratic in omega, so M is
% insensitive to that sign while G is not.

clear; clc;
startup_class;

rng(0);                                  % reproducible random poses
TOL      = 1e-9;                         % analytic comparisons
TOL_FD   = 1e-5;                         % finite-difference comparisons
nPoses   = 6;

fprintf("\n=========================================================\n");
fprintf("  run_01_validateDynamics\n");
fprintf("=========================================================\n");

p     = arm3Params();
robot = buildArm3Tree(p);

fprintf("\nModel: %d joints, %d bodies, payload m_p = %.3f kg\n", ...
        p.nJoints, numel(robot.Bodies), p.m_p);
fprintf("  l = [%.3f %.3f %.3f] m\n",   p.l);
fprintf("  R = [%.3f %.3f %.3f] m\n",   p.R);
fprintf("  m = [%.3f %.3f %.3f] kg\n",  p.m);
fprintf("  P = %.6f   Q = %.6f   S = %.6f  [kg*m^2]\n", p.P, p.Q, p.S);
fprintf("  N2 = %.6f  N3 = %.6f          [N*m]\n",      p.N2, p.N3);

% Random feasible poses, plus two deliberate ones
Q_test = zeros(nPoses, 3);
for k = 1:nPoses
    Q_test(k,:) = p.lim(:,1).' + rand(1,3).*(p.lim(:,2) - p.lim(:,1)).';
end
Q_test(1,:) = [0, 0, 0];                       % horizontal, straight
Q_test(2,:) = [0.7, pi/3, -pi/3];              % folded, elevated

allPass = true;

%% ------------------------------------------------------------------
%  V1 - Mass matrix
%  ------------------------------------------------------------------
fprintf("\n--- V1: mass matrix ------------------------------------\n");
errM = zeros(nPoses,1);
for k = 1:nPoses
    q = Q_test(k,:);
    Mh = arm3MassMatrix(q, p);
    Mn = massMatrix(robot, q);
    errM(k) = norm(Mh - Mn) / norm(Mn);
    fprintf("  pose %d  q = [%+6.3f %+6.3f %+6.3f]   rel err = %.3e\n", ...
            k, q, errM(k));
end
passV1 = all(errM < TOL);
reportPass("V1  mass matrix", passV1);
allPass = allPass && passV1;

%% ------------------------------------------------------------------
%  V2 - Gravity vector
%  ------------------------------------------------------------------
fprintf("\n--- V2: gravity vector ---------------------------------\n");
errG = zeros(nPoses,1);
for k = 1:nPoses
    q  = Q_test(k,:);
    Gh = arm3Gravity(q, p);
    Gn = gravityTorque(robot, q).';
    scale = max(norm(Gn), 1);                  % guard the all-zero pose
    errG(k) = norm(Gh - Gn) / scale;
    fprintf("  pose %d  |G_hand| = %8.4f   |G_num| = %8.4f   rel err = %.3e\n", ...
            k, norm(Gh), norm(Gn), errG(k));
end
passV2 = all(errG < TOL);
reportPass("V2  gravity vector", passV2);
if passV1 && ~passV2
    fprintf("  >> V1 passed but V2 failed: check the JointAxis sign on\n");
    fprintf("     joints 2 and 3 in buildArm3Tree. M is insensitive to it.\n");
end
allPass = allPass && passV2;

%% ------------------------------------------------------------------
%  V3 - Structural properties
%  ------------------------------------------------------------------
fprintf("\n--- V3: structural properties --------------------------\n");
symErr = 0; offDiag = 0; g1 = 0; minEig = inf;
for k = 1:nPoses
    q = Q_test(k,:);
    M = arm3MassMatrix(q, p);
    G = arm3Gravity(q, p);

    symErr  = max(symErr,  norm(M - M.'));
    offDiag = max(offDiag, max(abs([M(1,2), M(1,3), M(2,1), M(3,1)])));
    g1      = max(g1,      abs(G(1)));
    minEig  = min(minEig,  min(eig(M)));
end
fprintf("  max |M - M'|                    = %.3e\n", symErr);
fprintf("  max |M(1,2)|,|M(1,3)| (yaw dec.)= %.3e\n", offDiag);
fprintf("  max |G(1)|      (cyclic theta1) = %.3e\n", g1);
fprintf("  min eig(M)      (pos. definite) = %.6f\n", minEig);

passV3 = (symErr < TOL) && (offDiag < TOL) && (g1 < TOL) && (minEig > 0);
reportPass("V3  structure (symmetry, block-diagonal, G1=0, SPD)", passV3);
allPass = allPass && passV3;

%% ------------------------------------------------------------------
%  V4 - Skew-symmetry of Mdot - 2C, and C*qd against MATLAB
%  ------------------------------------------------------------------
fprintf("\n--- V4: Coriolis matrix --------------------------------\n");
skewErr = zeros(nPoses,1);
prodErr = zeros(nPoses,1);
for k = 1:nPoses
    q  = Q_test(k,:);
    qd = -1 + 2*rand(1,3);                     % rad/s

    [C, Mdot] = arm3Coriolis(q, qd, p);
    Sk = Mdot - 2*C;
    skewErr(k) = norm(Sk + Sk.') / max(norm(Sk), 1);

    cqd_hand = C * qd(:);
    cqd_num  = velocityProduct(robot, q, qd).';
    prodErr(k) = norm(cqd_hand - cqd_num) / max(norm(cqd_num), 1);

    fprintf("  pose %d  skew err = %.3e   C*qd err = %.3e\n", ...
            k, skewErr(k), prodErr(k));
end
passV4 = all(skewErr < TOL_FD) && all(prodErr < TOL_FD);
reportPass("V4  skew-symmetry of Mdot-2C, and C*qd vs velocityProduct", passV4);
allPass = allPass && passV4;

%% ------------------------------------------------------------------
%  V5 - Repeat V1 and V2 with a payload attached
%  ------------------------------------------------------------------
fprintf("\n--- V5: payload -----------------------------------------\n");
m_p = 2.0;                                      % kg
l_p = p.l(3);                                   % at the tip E
d   = 0.10;                                     % 10 cm cube, solid
I_p = (1/6)*m_p*d^2 * [1 1 1];

pp     = arm3Params(m_p=m_p, l_p=l_p, I_p=I_p);
robotP = buildArm3Tree(pp);

fprintf("  payload: m_p = %.2f kg at l_p = %.3f m, I_p = [%.4g %.4g %.4g]\n", ...
        m_p, l_p, I_p);

errMp = zeros(nPoses,1);
errGp = zeros(nPoses,1);
for k = 1:nPoses
    q = Q_test(k,:);

    errMp(k) = norm(arm3MassMatrix(q, pp) - massMatrix(robotP, q)) ...
             / norm(massMatrix(robotP, q));

    Gn = gravityTorque(robotP, q).';
    errGp(k) = norm(arm3Gravity(q, pp) - Gn) / max(norm(Gn), 1);

    fprintf("  pose %d  M err = %.3e   G err = %.3e\n", k, errMp(k), errGp(k));
end

% Unloaded limit: zero payload parameters must reproduce the base model
p0 = arm3Params(m_p=0);
limitErr = max([abs(p0.P - p.P), abs(p0.Q - p.Q), abs(p0.S - p.S), ...
                abs(p0.N2 - p.N2), abs(p0.N3 - p.N3)]);
fprintf("  unloaded-limit max constant deviation = %.3e\n", limitErr);

passV5 = all(errMp < TOL) && all(errGp < TOL) && (limitErr < TOL);
reportPass("V5  payload model and unloaded limit", passV5);
allPass = allPass && passV5;

%% ------------------------------------------------------------------
%  Summary
%  ------------------------------------------------------------------
fprintf("\n=========================================================\n");
if allPass
    fprintf("  ALL CHECKS PASSED. Dynamics are validated.\n");
else
    fprintf("  ONE OR MORE CHECKS FAILED. Do not proceed.\n");
end
fprintf("=========================================================\n\n");

%% ------------------------------------------------------------------
function reportPass(name, tf)
    if tf
        fprintf("  [PASS] %s\n", name);
    else
        fprintf("  [FAIL] %s\n", name);
    end
end
