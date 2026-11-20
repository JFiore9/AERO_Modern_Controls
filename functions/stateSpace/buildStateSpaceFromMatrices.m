function [sys, info] = buildStateSpaceFromMatrices(M, Kg, Dv, opts)
%BUILDSTATESPACEFROMMATRICES Linear state-space model from M, Kg and Dv.
%
% Syntax:
%   [sys, info] = buildStateSpaceFromMatrices(M, Kg, Dv)
%   [sys, info] = buildStateSpaceFromMatrices(M, Kg, Dv, OutputMatrix=Cy)
%
% Inputs:
%   M  - (n x n) mass matrix at the linearization pose, symmetric positive
%        definite [kg*m^2].
%   Kg - (n x n) gravity stiffness dG/dq at that pose, symmetric
%        [N*m/rad]. Pass zeros(n) for a gravity-free model.
%   Dv - (n x n) viscous damping, usually diagonal [N*m*s/rad].
%
% Name-value options:
%   OutputMatrix - (2n x 2n) or (p x 2n) output matrix Cy. Default I_2n
%                  (full-state measurement).
%   Name         - string for sys.Name. Default "".
%
% Outputs:
%   sys  - ss object with 2n states, n inputs.
%   info - struct: .M .Kg .Dv .n .A21 .A22 .B2 .condM .offDiagFracM
%                  .KgEigs (eigenvalues of M\Kg, signed)
%
% =========================================================================
% THE MODEL
% =========================================================================
%
% Linearizing the manipulator equation about an equilibrium (q_e, 0) with
% trim torque tau_e = G(q_e), and writing dq = q - q_e:
%
%   M*ddq + Dv*dq_dot + Kg*dq = dtau
%
% which is a mass-spring-damper in matrix form. Stacking x = [dq; dq_dot]:
%
%   A = [    0         I    ]        B = [   0    ]
%       [ -M\Kg     -M\Dv   ]            [ M^-1   ]
%
% The Coriolis matrix does not appear. C(q,qdot)*qdot is quadratic in qdot
% and qdot_e = 0, so it vanishes under both Jacobians.
%
% =========================================================================
% WHY THIS TAKES MATRICES AND NOT A ROBOT
% =========================================================================
%
% Everything robot-specific -- forward kinematics, inertia tensors, how the
% gravity vector was derived, whether rotor inertia was folded into M --
% has already happened by the time these three matrices exist. Keeping this
% function free of any robot or parameter-struct type means it serves the
% toy arm, a URDF-imported manipulator, or any other second-order
% mechanical system without modification.
%
% Compare buildLinearStateSpace, which is bound to the FR3 motorParams
% shape and hardcodes Kg = 0. That function is retained for the archived
% 7-DOF work; new models should use this one.
%
% =========================================================================
% WHAT TO EXPECT IN THE SPECTRUM
% =========================================================================
%
% The eigenvalues follow the structure of Kg:
%
%   Kg positive definite  -> oscillatory stable modes (pendulum)
%   Kg negative anywhere  -> right-half-plane poles (inverted pendulum)
%   Kg singular           -> a pole at the origin per null direction
%   Kg = 0 entirely       -> n poles at the origin, no oscillation
%
% For an articulated arm with a vertical base joint, Kg ALWAYS has a zero
% eigenvalue: gravity exerts no moment about a vertical axis, so the yaw
% coordinate is a free integrator at every pose. Such a system is never
% asymptotically stable in open loop.
%
% See also: ARM3STATESPACE, ANALYZEOPENLOOP, MODALDECOMPOSITION

    arguments
        M  double
        Kg double
        Dv double
        opts.OutputMatrix double = []
        opts.Name (1,1) string = ""
    end

    n = size(M,1);
    assert(isequal(size(M), [n n]),  "M must be square.");
    assert(isequal(size(Kg),[n n]), "Kg must match M in size.");
    assert(isequal(size(Dv),[n n]), "Dv must match M in size.");

    M = (M + M.')/2;                       % symmetrize round-off
    if ~all(eig(M) > 0)
        error("buildStateSpaceFromMatrices:notSPD", ...
              "M is not positive definite.");
    end
    if norm(Kg - Kg.') > 1e-9*max(norm(Kg),1)
        warning("buildStateSpaceFromMatrices:KgAsymmetric", ...
            "Kg is not symmetric. It is the Hessian of potential energy " + ...
            "and must be; check the derivation.");
    end

    Z = zeros(n);  I = eye(n);

    A21 = -(M \ Kg);
    A22 = -(M \ Dv);
    B2  = inv(M);

    A = [Z,   I;
         A21, A22];
    B = [Z; B2];

    if isempty(opts.OutputMatrix)
        Cy = eye(2*n);
    else
        Cy = opts.OutputMatrix;
        assert(size(Cy,2) == 2*n, "OutputMatrix must have 2n columns.");
    end
    Dy = zeros(size(Cy,1), n);

    sys = ss(A, B, Cy, Dy);
    sys.StateName = [compose("q%d",1:n), compose("qd%d",1:n)];
    sys.InputName = compose("tau%d",1:n);
    sys.Name      = char(opts.Name);

    % --- Diagnostics ------------------------------------------------------
    ev = sort(real(eig(M \ Kg)));

    info.M   = M;    info.Kg = Kg;   info.Dv = Dv;   info.n = n;
    info.A21 = A21;  info.A22 = A22; info.B2 = B2;
    info.condM = cond(M);
    info.offDiagFracM = norm(M - diag(diag(M))) / norm(M);
    info.KgEigs = ev.';
    % Signed undamped natural frequencies; negative = unstable direction
    info.wnSigned = (sign(ev) .* sqrt(abs(ev))).';

end
