function S = selectLinearizationPose(p, opts)
%SELECTLINEARIZATIONPOSE Sweep the workspace and choose linearization poses.
%
% Syntax:
%   S = selectLinearizationPose(arm3Params())
%   S = selectLinearizationPose(p, nGrid=120, SigmaFloor=0.30)
%
% Input:
%   p - parameter struct from arm3Params.
%
% Name-value options:
%   nGrid      - (default 101) grid points per axis over (theta2, theta3).
%   SigmaFloor - (default 0.25) minimum acceptable sigma_min(J), as a
%                FRACTION of the maximum sigma_min found on the grid.
%                Poses below this are excluded as too close to singular.
%   MinHeight  - (default 0.05) minimum end-effector height above the
%                ground plane [m]. The arm is base-mounted at z = 0, so
%                configurations folded below the table are excluded.
%                NOTE: this is a crude proxy. Self-collision with the base
%                column and link-on-link interference are NOT modeled.
%   theta1     - (default 0) base yaw for the returned poses. Kg, M and
%                the singular values of J are all independent of theta1.
%
% Output:
%   S - struct with fields:
%       .TH2, .TH3     (nGrid x nGrid) meshgrids [rad]
%       .normKg        (nGrid x nGrid) ||Kg||_F            [N*m/rad]
%       .sigMin        (nGrid x nGrid) sigma_min(J)        [m/rad]
%       .detJ          (nGrid x nGrid) det(J)
%       .normG         (nGrid x nGrid) ||G||               [N*m]
%       .height        (nGrid x nGrid) end-effector height [m]
%       .score         (nGrid x nGrid) normalized product, NaN where the
%                      sigma floor is violated
%       .qNominal      (1x3) pose 1: best joint stiffness + conditioning
%       .qLowStiff     (1x3) pose 2: minimum ||Kg|| above the floor
%       .qHighStiff    (1x3) pose 3: maximum ||Kg|| above the floor
%       .sigFloorAbs   scalar absolute sigma floor used
%
% =========================================================================
% THE THREE CRITERIA
% =========================================================================
%
% GRAVITY STIFFNESS  ||Kg||  should be LARGE. As Kg -> 0 the A(2,1) block
%   vanishes, all six eigenvalues migrate to the origin, and the model has
%   no oscillatory content and no defined damping ratios. Kg scales with
%   sin(theta2), so this favours near-vertical configurations.
%
% JACOBIAN CONDITIONING  sigma_min(J)  should be bounded away from zero.
%   det(J) = -rho_E*l2*l3*sin(theta3) vanishes at the shoulder singularity
%   (rho_E = 0, interior to the workspace) and the elbow singularity
%   (sin(theta3) = 0, at the boundary). With a square Jacobian there is no
%   pseudoinverse to absorb rank loss: the NZSP trim equation simply has
%   no solution there.
%
% VALIDITY RADIUS  is computed separately, per pose, by
%   linearizationValidityRadius -- a full grid of radii would be
%   needlessly expensive and it is only meaningful at a chosen pose.
%
% =========================================================================
% THE CONFLICT, AND WHY THREE POSES
% =========================================================================
%
% Maximum stiffness and acceptable conditioning are MUTUALLY EXCLUSIVE at
% the extreme: the four natural equilibria (G = 0, both links vertical)
% maximize stiffness but all have rho_E = 0 and sit exactly on the
% shoulder singularity. The nominal pose must therefore be a forced
% equilibrium representing a compromise.
%
% Following standard practice in flight dynamics, where a linear model is
% evaluated at several flight conditions spanning the envelope, three
% poses are returned. They are chosen by three different objectives on the
% same sweep rather than by hand, so the selection is reproducible:
%
%   qNominal   - maximizes the normalized product of stiffness and
%                conditioning. All controller design happens here.
%   qLowStiff  - minimizes ||Kg|| subject to the sigma floor. Demonstrates
%                the degenerate limit: poles collapsing toward the origin.
%   qHighStiff - maximizes ||Kg|| subject to the sigma floor. Strongest
%                oscillatory content, possibly right-half-plane poles.
%
% Complete analysis is performed at qNominal; the other two contribute an
% eigenvalue row each to a comparison table.
%
% See also: ARM3JACOBIAN, ARM3GRAVITYJACOBIAN, LINEARIZATIONVALIDITYRADIUS

    arguments
        p (1,1) struct
        opts.nGrid      (1,1) double = 101
        opts.SigmaFloor (1,1) double = 0.25
        opts.MinHeight  (1,1) double = 0.05
        opts.theta1     (1,1) double = 0
    end

    n = opts.nGrid;

    th2v = linspace(p.lim(2,1), p.lim(2,2), n);
    th3v = linspace(p.lim(3,1), p.lim(3,2), n);
    [TH2, TH3] = meshgrid(th2v, th3v);

    normKg = zeros(size(TH2));
    sigMin = zeros(size(TH2));
    detJ   = zeros(size(TH2));
    normG  = zeros(size(TH2));
    height = zeros(size(TH2));

    for k = 1:numel(TH2)
        q = [opts.theta1, TH2(k), TH3(k)];

        Kg = arm3GravityJacobian(q, p);
        normKg(k) = norm(Kg, "fro");

        [J, pE, dJ] = arm3Jacobian(q, p);
        sigMin(k)  = min(svd(J));
        detJ(k)    = dJ;
        height(k)  = pE(3);

        normG(k) = norm(arm3Gravity(q, p));
    end

    % ---------------------------------------------------------------------
    % Feasibility: away from singular AND above the ground plane
    % ---------------------------------------------------------------------
    sigFloorAbs = opts.SigmaFloor * max(sigMin(:));
    feasible    = (sigMin >= sigFloorAbs) & (height >= opts.MinHeight);

    kgN  = normKg / max(normKg(:));
    sigN = sigMin / max(sigMin(:));

    score = kgN .* sigN;
    score(~feasible) = NaN;

    % --- Pose 1: nominal --------------------------------------------------
    [~, iNom] = max(score(:));
    qNominal  = [opts.theta1, TH2(iNom), TH3(iNom)];

    % --- Pose 2: lowest stiffness that is still well conditioned ---------
    kgMasked = normKg;
    kgMasked(~feasible) = Inf;
    [~, iLow] = min(kgMasked(:));
    qLowStiff = [opts.theta1, TH2(iLow), TH3(iLow)];

    % --- Pose 3: highest stiffness that is still well conditioned --------
    kgMasked2 = normKg;
    kgMasked2(~feasible) = -Inf;
    [~, iHigh] = max(kgMasked2(:));
    qHighStiff = [opts.theta1, TH2(iHigh), TH3(iHigh)];

    % ---------------------------------------------------------------------
    S = struct( ...
        "TH2", TH2, "TH3", TH3, ...
        "normKg", normKg, "sigMin", sigMin, "detJ", detJ, "normG", normG, ...
        "height", height, ...
        "score", score, "feasible", feasible, "sigFloorAbs", sigFloorAbs, ...
        "minHeight", opts.MinHeight, ...
        "qNominal", qNominal, "qLowStiff", qLowStiff, "qHighStiff", qHighStiff);

end
