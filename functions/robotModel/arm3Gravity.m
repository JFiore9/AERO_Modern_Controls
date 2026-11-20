function [G, Kg] = arm3Gravity(q, p)
%ARM3GRAVITY Hand-derived gravity torque vector for the 3-DOF arm.
%
% Syntax:
%   G        = arm3Gravity(q, p)
%   [G, Kg]  = arm3Gravity(q, p)
%
% Inputs:
%   q - (1x3) or (3x1) joint configuration [rad].
%   p - parameter struct from arm3Params.
%
% Outputs:
%   G  - (3x1) gravity torque [N*m]. This is the torque that must be
%        SUPPLIED to hold the arm statically, i.e. tau_e = G(q_e).
%   Kg - (3x3) gravity stiffness matrix dG/dq [N*m/rad]. Symmetric.
%
% =========================================================================
% RESULT
% =========================================================================
%
%          |            0              |
%   G  =   |  N2*c2 + N3*c23           |
%          |       N3*c23              |
%
%          | 0          0                      0         |
%   Kg =   | 0   -(N2*s2 + N3*s23)        -N3*s23        |
%          | 0       -N3*s23              -N3*s23        |
%
% =========================================================================
% WHY G(1) IS IDENTICALLY ZERO
% =========================================================================
%
% theta1 is a cyclic coordinate: it appears nowhere in the potential
% energy, because gravity acts along -n3-hat and exerts no moment about a
% vertical axis. Hence G(1) = 0 exactly, for every configuration and every
% parameter set, and the first row and column of Kg vanish.
%
% CONSEQUENCE FOR STABILITY: Kg always has a zero eigenvalue with
% eigenvector e1. Gravity provides no restoring stiffness about the yaw
% axis, so the yaw coordinate remains a free integrator and the system
% retains a pair of poles at the origin regardless of the linearization
% pose. The arm is therefore never asymptotically stable in open loop.
% This is a property of the geometry, not of the pose selection.
%
% =========================================================================
% ORIGIN OF Kg
% =========================================================================
%
% Kg is not a diagnostic quantity -- it IS the A(2,1) block of the
% linearized state-space model. Substituting q = q_e + dq into the
% manipulator equation and expanding G to first order gives
%
%   M*ddq + Dv*dq_dot + Kg*dq = dtau,
%
% a mass-spring-damper in which Kg plays the role of the spring constant.
% Unlike a physical spring, Kg may be negative (inverted pendulum).
%
% Kg = dG/dq = d^2V/dq^2 is the Hessian of the potential energy and is
% therefore SYMMETRIC. An asymmetric result indicates an algebra error.
%
% MAGNITUDE NOTE: Kg scales with sin(theta2) while G scales with
% cos(theta2). Gravity stiffness is therefore MAXIMAL with the links
% vertical and VANISHES with the links horizontal -- in opposition to the
% holding torque. A pose chosen to maximize gravity loading will have
% negligible gravity stiffness and a degenerate linear model.
%
% See also: ARM3PARAMS, ARM3MASSMATRIX, ARM3GRAVITYJACOBIAN

    arguments
        q double
        p (1,1) struct
    end

    q = q(:).';
    assert(numel(q) == 3, "arm3Gravity: q must have 3 elements.");

    th2 = q(2);
    th3 = q(3);

    c2  = cos(th2);        s2  = sin(th2);
    c23 = cos(th2 + th3);  s23 = sin(th2 + th3);

    % --- Gravity torque ------------------------------------------------
    G = [ 0;
          p.N2*c2 + p.N3*c23;
          p.N3*c23 ];

    % --- Gravity stiffness ---------------------------------------------
    if nargout > 1
        Kg = [ 0,  0,                        0;
               0, -(p.N2*s2 + p.N3*s23),    -p.N3*s23;
               0, -p.N3*s23,                -p.N3*s23 ];
    end

end
