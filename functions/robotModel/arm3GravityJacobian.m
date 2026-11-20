function [Kg, fdErr] = arm3GravityJacobian(q, p, opts)
%ARM3GRAVITYJACOBIAN Gravity stiffness matrix dG/dq for the 3-DOF arm.
%
% Syntax:
%   Kg          = arm3GravityJacobian(q, p)
%   Kg          = arm3GravityJacobian(q, p, Method="fd")
%   [Kg, fdErr] = arm3GravityJacobian(q, p, Verify=true)
%
% Inputs:
%   q - (1x3) or (3x1) joint configuration [rad].
%   p - parameter struct from arm3Params.
%
% Name-value options:
%   Method - "analytic" (default) or "fd" (central differences on G).
%   Verify - (default false) compute both and return their difference in
%            fdErr. Used by the validation scripts.
%   h      - (default 1e-6) finite-difference step [rad].
%
% Outputs:
%   Kg    - (3x3) gravity stiffness [N*m/rad]. Symmetric.
%   fdErr - relative difference between the analytic and finite-difference
%           results. NaN unless Verify=true.
%
% =========================================================================
% WHAT THIS IS
% =========================================================================
%
% Kg is the A(2,1) block of the linearized state-space model -- not a
% diagnostic. Substituting q = q_e + dq into the manipulator equation and
% expanding G to first order gives
%
%   M*d2q + Dv*dq_dot + Kg*dq = dtau,
%
% a mass-spring-damper in which Kg is the spring constant. Setting
% dq = v*exp(j*w*t) with Dv = 0 gives the generalized eigenproblem
%
%   Kg*v = w^2 * M*v,
%
% so the open-loop natural frequencies are sqrt(eig(M\Kg)) and the mode
% shapes are its eigenvectors. If Kg vanishes there are no oscillatory
% modes and every pole collapses to the origin.
%
% Kg = dG/dq = d^2V/dq^2 is the Hessian of the potential energy, hence
% SYMMETRIC. Unlike a physical spring it may be negative definite, which
% is the inverted-pendulum case and produces right-half-plane poles.
%
% =========================================================================
% TWO STRUCTURAL FACTS
% =========================================================================
%
% 1. The first row and column of Kg vanish identically, because theta1 is
%    cyclic and gravity exerts no moment about a vertical axis. Kg
%    therefore ALWAYS has a zero eigenvalue with eigenvector e1, so the
%    yaw coordinate is a free integrator at every pose and the arm is
%    never asymptotically stable in open loop. This is geometry, not a
%    consequence of the pose choice.
%
% 2. Kg scales with sin(theta2) while the holding torque G scales with
%    cos(theta2). Gravity stiffness is MAXIMAL with the links vertical and
%    VANISHES with them horizontal -- opposite to the holding torque. A
%    pose chosen to maximize gravity loading has a degenerate linear model.
%
%    Note the tension this creates: the four natural equilibria
%    (G = 0, both links vertical) maximize stiffness but all have
%    rho_E = 0, i.e. they sit exactly on the shoulder singularity.
%
% See also: ARM3GRAVITY, SELECTLINEARIZATIONPOSE, BUILDLINEARSTATESPACE

    arguments
        q double
        p (1,1) struct
        opts.Method (1,1) string {mustBeMember(opts.Method, ["analytic","fd"])} = "analytic"
        opts.Verify (1,1) logical = false
        opts.h      (1,1) double  = 1e-6
    end

    q = q(:).';
    assert(numel(q) == 3, "arm3GravityJacobian: q must have 3 elements.");

    fdErr = NaN;

    % --- Analytic (from arm3Gravity's second output) --------------------
    [~, Kg_a] = arm3Gravity(q, p);

    % --- Central differences --------------------------------------------
    needFD = (opts.Method == "fd") || opts.Verify;
    if needFD
        Kg_f = zeros(3);
        for k = 1:3
            qp = q;  qp(k) = qp(k) + opts.h;
            qm = q;  qm(k) = qm(k) - opts.h;
            Kg_f(:,k) = (arm3Gravity(qp, p) - arm3Gravity(qm, p)) / (2*opts.h);
        end
    end

    if opts.Method == "fd"
        Kg = Kg_f;
    else
        Kg = Kg_a;
    end

    if opts.Verify
        fdErr = norm(Kg_a - Kg_f) / max(norm(Kg_a), 1);
    end

end
