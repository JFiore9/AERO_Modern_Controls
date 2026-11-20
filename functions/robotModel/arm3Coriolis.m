function [C, Mdot] = arm3Coriolis(q, qd, p)
%ARM3CORIOLIS Hand-derived Coriolis/centrifugal matrix for the 3-DOF arm.
%
% Syntax:
%   C          = arm3Coriolis(q, qd, p)
%   [C, Mdot]  = arm3Coriolis(q, qd, p)
%
% Inputs:
%   q  - (1x3) or (3x1) joint configuration [rad].
%   qd - (1x3) or (3x1) joint rates [rad/s].
%   p  - parameter struct from arm3Params.
%
% Outputs:
%   C    - (3x3) Coriolis matrix such that C*qd is the velocity-dependent
%          generalized force [N*m]. Christoffel-symbol form.
%   Mdot - (3x3) time derivative of the mass matrix along (q, qd). Used by
%          the skew-symmetry check in run_01_validateDynamics.
%
% =========================================================================
% RESULT
% =========================================================================
%
% With Izz' = dIzz/dtheta2 and Izz'' = dIzz/dtheta3,
%
%        | (1/2)(Izz'*w2 + Izz''*w3)   (1/2)Izz'*w1    (1/2)Izz''*w1 |
%   C =  |   -(1/2)Izz'*w1               -S*s3*w3      -S*s3*(w2+w3) |
%        |   -(1/2)Izz''*w1               S*s3*w2             0      |
%
% where wi denotes qd(i).
%
% =========================================================================
% NOTES
% =========================================================================
%
% NOT UNIQUE. Many matrices satisfy C*qd = (the correct velocity-dependent
% force); only the PRODUCT is physically determined. The Christoffel choice
% implemented here is standard because it makes Mdot - 2*C skew-symmetric,
% a consequence of energy conservation that provides an independent check
% on the derivation (test V4).
%
% VELOCITY COUPLING. M(1,2) = M(1,3) = 0 but C(1,2), C(1,3) are non-zero:
% yaw and pitch are inertially decoupled yet velocity-coupled. The
% qd(1)^2 terms in rows 2 and 3 are centrifugal (spinning the base throws
% the arm outward); the qd(1)*qd(2) and qd(1)*qd(3) terms in row 1 are the
% Coriolis counterparts (extending the arm slows the spin).
%
% ABSENT FROM THE LINEAR MODEL. Every entry of C carries at least one
% velocity factor, so C(q_e, 0) = 0 identically and C contributes NOTHING
% to the A matrix. It is required for nonlinear simulation and for
% validating the linearization, not for the state-space model itself.
%
% See also: ARM3MASSMATRIX, ARM3GRAVITY

    arguments
        q  double
        qd double
        p  (1,1) struct
    end

    q  = q(:).';
    qd = qd(:).';
    assert(numel(q)  == 3, "arm3Coriolis: q must have 3 elements.");
    assert(numel(qd) == 3, "arm3Coriolis: qd must have 3 elements.");

    th3 = q(3);
    s3  = sin(th3);

    w1 = qd(1);  w2 = qd(2);  w3 = qd(3);

    [~, ~, dIzz] = arm3MassMatrix(q, p);
    dI2 = dIzz(1);          % dIzz/dtheta2
    dI3 = dIzz(2);          % dIzz/dtheta3

    S = p.S;

    C = [ 0.5*(dI2*w2 + dI3*w3),   0.5*dI2*w1,        0.5*dI3*w1;
         -0.5*dI2*w1,             -S*s3*w3,          -S*s3*(w2 + w3);
         -0.5*dI3*w1,              S*s3*w2,           0 ];

    % ---------------------------------------------------------------------
    % Mdot = sum_k (dM/dq_k) * qd_k
    %
    % M depends on theta2 and theta3 only. The lower-right block depends on
    % theta3 alone, so only M(1,1) varies with theta2.
    % ---------------------------------------------------------------------
    if nargout > 1
        dM22_dth3 = -2*S*s3;
        dM23_dth3 =   -S*s3;

        % dM/dtheta2 : only the Izz entry changes
        dM_dth2 = zeros(3);
        dM_dth2(1,1) = dI2;

        % dM/dtheta3 : Izz entry plus the planar block
        dM_dth3 = zeros(3);
        dM_dth3(1,1) = dI3;
        dM_dth3(2,2) = dM22_dth3;
        dM_dth3(2,3) = dM23_dth3;
        dM_dth3(3,2) = dM23_dth3;
        % dM_dth3(3,3) = 0 since M(3,3) = Q is constant

        Mdot = dM_dth2*w2 + dM_dth3*w3;
    end

end
