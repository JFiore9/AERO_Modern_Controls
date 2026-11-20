function [sys, info] = arm3StateSpace(q0, p, opts)
%ARM3STATESPACE Linearized state-space model of the 3-DOF arm at a pose.
%
% Syntax:
%   [sys, info] = arm3StateSpace(q0, p)
%   [sys, info] = arm3StateSpace(q0, p, Output="task")
%   [sys, info] = arm3StateSpace(q0, p, Gravity=false)
%
% Inputs:
%   q0 - (1x3) linearization pose [rad]. Must lie within the joint limits.
%   p  - parameter struct from arm3Params.
%
% Name-value options:
%   Output  - "state" (default) gives Cy = I_6, full-state measurement.
%             "task" gives Cy = [J(q0), 0], end-effector position output.
%   Gravity - (default true) include the gravity stiffness Kg. Set false to
%             reproduce the degenerate free-fall model for comparison.
%   Name    - string label for sys.Name.
%
% Outputs:
%   sys  - ss object, 6 states, 3 inputs.
%   info - struct from buildStateSpaceFromMatrices, extended with:
%            .q0    linearization pose
%            .ue    trim torque G(q0) [N*m] -- the EQUILIBRIUM INPUT
%            .J     task Jacobian at q0
%            .detJ, .sigMinJ
%            .pE    end-effector position [m]
%
% =========================================================================
% DEVIATION VARIABLES -- EASY TO FORGET
% =========================================================================
%
% The returned model is in DEVIATIONS from the equilibrium:
%
%   dx = x - [q0; 0],     du = tau - G(q0)
%
% Commanding du = 0 means commanding tau = G(q0), the gravity-hold torque,
% NOT zero torque. Any controller built on this model must add info.ue as
% feedforward, which is exactly the trim term the NZSP family computes.
%
% In the gravity-free model this term was identically zero, which is why
% NZSP collapsed into a plain regulator there and does real work here.
%
% =========================================================================
% TASK-SPACE OUTPUT
% =========================================================================
%
% Output="task" sets Cy = [J(q0), 0], the linearized forward kinematics
% dp = J(q0)*dq. Because this arm has a SQUARE Jacobian, the resulting
% set-point trim equation is square and admits a unique solution -- which
% is the reason this arm was chosen over a redundant one. Validity is
% limited to the neighbourhood of q0 where J(q0) is a good approximation;
% see linearizationValidityRadius.
%
% See also: BUILDSTATESPACEFROMMATRICES, ARM3PARAMS, ANALYZEOPENLOOP

    arguments
        q0 double
        p  (1,1) struct
        opts.Output  (1,1) string {mustBeMember(opts.Output,["state","task"])} = "state"
        opts.Gravity (1,1) logical = true
        opts.Name    (1,1) string = "arm3"
    end

    q0 = q0(:).';
    assert(numel(q0) == 3, "arm3StateSpace: q0 must have 3 elements.");

    viol = find(q0(:) < p.lim(:,1) | q0(:) > p.lim(:,2));
    if ~isempty(viol)
        error("arm3StateSpace:poseLimits", ...
              "q0 violates joint limits at joint(s) %s.", mat2str(viol.'));
    end

    % --- Constituent matrices -------------------------------------------
    M  = arm3MassMatrix(q0, p);
    ue = arm3Gravity(q0, p);

    if opts.Gravity
        Kg = arm3GravityJacobian(q0, p);
    else
        Kg = zeros(3);
    end

    [J, pE, detJ] = arm3Jacobian(q0, p);

    % --- Output matrix ----------------------------------------------------
    switch opts.Output
        case "state"
            Cy = eye(6);
        case "task"
            Cy = [J, zeros(3)];
    end

    % --- Build ------------------------------------------------------------
    [sys, info] = buildStateSpaceFromMatrices(M, Kg, p.Dv, ...
                      OutputMatrix=Cy, Name=opts.Name);

    if opts.Output == "task"
        sys.OutputName = ["px";"py";"pz"];
    end

    % --- Extend info ------------------------------------------------------
    info.q0       = q0;
    info.ue       = ue;
    info.J        = J;
    info.detJ     = detJ;
    info.sigMinJ  = min(svd(J));
    info.pE       = pE;
    info.gravity  = opts.Gravity;
    info.output   = opts.Output;

end
