function [sys, info] = buildLinearStateSpace(robot, q0, motorParams, opts)
%BUILDLINEARSTATESPACE Linearized rigid-body state-space model of a manipulator.
%
% Syntax:
%   [sys, info] = buildLinearStateSpace(robot, q0, motorParams)
%   [sys, info] = buildLinearStateSpace(robot, q0, motorParams, DampingFrame="motor")
%   [sys, info] = buildLinearStateSpace(robot, q0, motorParams, Damping=[...])
%
% Inputs:
%   robot       - rigidBodyTree. Gravity should already be set by the caller
%                 (robot.Gravity = [0 0 0] for on-orbit).
%   q0          - (1 x n) or (n x 1) linearization pose [rad]. Row format is
%                 the project convention; either is accepted.
%   motorParams - struct from loadMotorParams(..., RequireDynamicsPath=true).
%                 Uses .N, .J_m, .nJoints, and .raw.damping if Damping is
%                 not supplied explicitly.
%
% Name-value options:
%   DampingFrame        - "output" (default) or "motor". Selects how the raw
%                         damping value is interpreted. See DAMPING below.
%   Damping             - (1 x n) explicit viscous damping [N*m*s/rad],
%                         output-referred. Overrides DampingFrame entirely.
%   IncludeRotorInertia - (default true) include the N^2*J_m term. Set false
%                         ONLY to demonstrate how wrong the model gets
%                         without it; see WARNING below.
%
% Outputs:
%   sys  - ss object, 2n states, n inputs, 2n outputs.
%   info - struct of everything needed to reproduce and report the model:
%            .q0, .M, .Mbar, .D, .N, .J_m, .n
%            .dampingFrame, .includeRotorInertia
%            .offDiagFracM, .offDiagFracMbar   inertial coupling metrics
%            .condM, .condMbar                 conditioning
%            .linkOverRotor                    per-joint inertia ratio
%
% =========================================================================
% MODEL
% =========================================================================
%
% Starting from the manipulator equation (Lynch & Park, Modern Robotics,
% Ch. 8, Eq. 8.1), with gravity neglected (free fall in orbit):
%
%   M(q) qddot + C(q,qdot) qdot + D qdot = tau
%
% Linearizing about (q0, qdot0 = 0):
%   - M(q) -> M(q0), a constant matrix
%   - C(q,qdot) qdot is quadratic in qdot and vanishes to first order
%
% leaving
%
%   Mbar qddot + D qdot = tau,     Mbar = M(q0) + N^2 * J_m
%
% With x = [q; qdot] and u = tau:
%
%   xdot = [ 0      I     ] x + [ 0        ] u
%          [ 0  -Mbar\D   ]     [ Mbar^-1  ]
%
%   y    = I x                   (full state assumed measurable)
%
% =========================================================================
% WHAT TO EXPECT
% =========================================================================
%
% With no gravity and no joint stiffness, the first block-column of A is
% zero, so n eigenvalues sit at EXACTLY the origin. These are rigid-body
% modes: nothing restores position. The remaining n eigenvalues are the real
% negatives of eig(Mbar\D) -- first order, no oscillation.
%
% Report this as MARGINALLY STABLE, not "stable". The origin poles are
% simple (not repeated in a Jordan block) as long as D is positive definite.
% If D = 0 they become double poles and the system is Lyapunov UNSTABLE.
%
% Do not report wn or zeta for the origin poles; they are undefined. The
% damped poles are first order, so only tau_i = 1/|lambda_i| is meaningful.
%
% Complex eigenvalues indicate a bug -- most likely a non-symmetric Mbar or
% an indefinite D.
%
% =========================================================================
% DAMPING -- THE WEAKEST PART OF THIS MODEL
% =========================================================================
%
% D sets every non-zero pole, and its reference frame is NOT documented by
% Franka. Two defensible readings of dynamics.yaml damping = 0.003:
%
%   DampingFrame = "output" (default)
%       D = diag(raw.damping). Justified because damping is a STANDARD URDF
%       <dynamics> attribute and the URDF spec defines it at the joint
%       (output) side, in N*m*s/rad.
%
%   DampingFrame = "motor"
%       D = N^2 * diag(raw.damping). If the value is motor-side, it must be
%       reflected. On joints 1-4 this is a factor of 14400.
%
% These give open-loop time constants differing by ~4 orders of magnitude.
% RUN BOTH and report the spread. Presenting one silently is not defensible.
%
% =========================================================================
% WARNING ON IncludeRotorInertia
% =========================================================================
%
% For the FR3, M(q0) at the mid-range pose has M_77 = 1.19e-4 kg*m^2 because
% joint 7's only outboard body is a massless flange frame. Without the rotor
% term, cond(M) ~ 2e4 and joint 7's pole is meaningless. IncludeRotorInertia
% = false exists to demonstrate that failure, not to model anything real.
%
% See also: LOADMOTORPARAMS, ANALYZEOPENLOOP, MASSMATRIX

    arguments
        robot                       rigidBodyTree
        q0                   (1,:)  double
        motorParams          (1,1)  struct
        opts.DampingFrame    (1,1)  string  {mustBeMember(opts.DampingFrame, ["output","motor"])} = "output"
        opts.Damping                double  = []
        opts.IncludeRotorInertia (1,1) logical = true
    end

    n = motorParams.nJoints;

    % ---- Validate pose ---------------------------------------------------
    q0 = q0(:).';                                   % force row
    if numel(q0) ~= n
        error("buildLinearStateSpace:poseSize", ...
              "q0 has %d elements but motorParams.nJoints = %d.", numel(q0), n);
    end

    lims = jointPositionLimits(robot, n);
    viol = find(q0(:) < lims(:,1) | q0(:) > lims(:,2));
    if ~isempty(viol)
        error("buildLinearStateSpace:poseLimits", ...
              "q0 violates joint limits at joint(s) %s.\n" + ...
              "  Linearizing outside the feasible set gives a model of a pose " + ...
              "the robot cannot reach.", mat2str(viol.'));
    end

    % ---- Mass matrix -----------------------------------------------------
    M = massMatrix(robot, q0);                      % n x n, link inertia only
    M = (M + M.') / 2;                              % symmetrize round-off

    N   = diag(motorParams.N(:));
    Jm  = diag(motorParams.J_m(:));
    rot = N.^2 * Jm;                                % reflected rotor inertia

    if opts.IncludeRotorInertia
        Mbar = M + rot;
    else
        Mbar = M;
        warning("buildLinearStateSpace:noRotorInertia", ...
            "Rotor inertia EXCLUDED. This model is not physical -- " + ...
            "see the WARNING section of the help text.");
    end

    if ~all(eig(Mbar) > 0)
        error("buildLinearStateSpace:notSPD", ...
              "Mbar is not positive definite. Check the URDF inertials.");
    end

    % ---- Damping ---------------------------------------------------------
    if ~isempty(opts.Damping)
        if numel(opts.Damping) ~= n
            error("buildLinearStateSpace:dampingSize", ...
                  "Damping has %d elements but nJoints = %d.", numel(opts.Damping), n);
        end
        D = diag(opts.Damping(:));
        dampingFrame = "explicit";
    else
        if ~isfield(motorParams, "raw") || ~isfield(motorParams.raw, "damping")
            error("buildLinearStateSpace:noDamping", ...
                  "motorParams has no .raw.damping and no Damping was supplied.");
        end
        dRaw = motorParams.raw.damping(:);
        switch opts.DampingFrame
            case "output", D = diag(dRaw);
            case "motor",  D = N.^2 * diag(dRaw);
        end
        dampingFrame = opts.DampingFrame;
    end

    % ---- Assemble --------------------------------------------------------
    Z = zeros(n); I = eye(n);

    A  = [Z,  I;
          Z, -(Mbar \ D)];
    B  = [Z; inv(Mbar)];
    Cm = eye(2*n);
    Dm = zeros(2*n, n);

    sys = ss(A, B, Cm, Dm);
    sys.StateName  = [compose("q%d", 1:n), compose("qd%d", 1:n)];
    sys.InputName  = compose("tau%d", 1:n);
    sys.OutputName = sys.StateName;
    sys.Name       = char(motorParams.robotName);

    % ---- Diagnostics for the report -------------------------------------
    info.q0                  = q0;
    info.n                   = n;
    info.M                   = M;
    info.Mbar                = Mbar;
    info.D                   = D;
    info.N                   = motorParams.N(:).';
    info.J_m                 = motorParams.J_m(:).';
    info.rotorReflected      = diag(rot).';
    info.dampingFrame        = dampingFrame;
    info.includeRotorInertia = opts.IncludeRotorInertia;

    info.linkOverRotor = (diag(M) ./ diag(rot)).';
    info.offDiagFracM    = norm(M    - diag(diag(M)))    / norm(M);
    info.offDiagFracMbar = norm(Mbar - diag(diag(Mbar))) / norm(Mbar);
    info.condM    = cond(M);
    info.condMbar = cond(Mbar);

end

% =========================================================================
function lims = jointPositionLimits(robot, n)
% Extract (n x 2) position limits in joint order, skipping fixed joints.

    lims = zeros(n, 2);
    k = 0;
    for i = 1:numel(robot.Bodies)
        J = robot.Bodies{i}.Joint;
        if ~strcmp(J.Type, 'fixed')
            k = k + 1;
            if k > n, break; end
            lims(k,:) = J.PositionLimits;
        end
    end

    if k < n
        error("buildLinearStateSpace:jointCount", ...
              "Found %d revolute/prismatic joints but expected %d.", k, n);
    end
end
