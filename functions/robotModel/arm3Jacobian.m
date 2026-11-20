function [J, pE, detJ] = arm3Jacobian(q, p)
%ARM3JACOBIAN Task-space position Jacobian for the 3-DOF articulated arm.
%
% Syntax:
%   J              = arm3Jacobian(q, p)
%   [J, pE]        = arm3Jacobian(q, p)
%   [J, pE, detJ]  = arm3Jacobian(q, p)
%
% Inputs:
%   q - (1x3) or (3x1) joint configuration [rad].
%   p - parameter struct from arm3Params.
%
% Outputs:
%   J    - (3x3) Jacobian d(pE)/dq [m/rad]. SQUARE, which is the whole
%          reason this arm was chosen over a redundant one.
%   pE   - (3x1) end-effector position in the inertial frame N [m].
%   detJ - scalar determinant, in closed form (see below).
%
% =========================================================================
% FORWARD KINEMATICS
% =========================================================================
%
% In frame A (yawed by theta1), the end effector sits at a horizontal reach
% rho_E along a1-hat and a height h_E along a3-hat:
%
%   rho_E = l2*c2 + l3*c23
%   h_E   = l1 + l2*s2 + l3*s23
%
% Rotating into the inertial frame,
%
%   pE = [ rho_E*cos(theta1) ;  rho_E*sin(theta1) ;  h_E ].
%
% =========================================================================
% DETERMINANT -- CLOSED FORM
% =========================================================================
%
%   det(J) = -rho_E * l2 * l3 * sin(theta3)
%
% This factors the two singular families exactly:
%
%   SHOULDER singularity:  rho_E = 0, the wrist centre lies on the yaw
%       axis. Base yaw then produces no end-effector motion. This lies in
%       the INTERIOR of the workspace, which makes it the dangerous one --
%       the arm looks perfectly reasonable there.
%
%   ELBOW singularity:  sin(theta3) = 0, the arm is fully extended or
%       fully folded. This lies on the workspace boundary.
%
% Because the Jacobian is square there is no pseudoinverse to absorb rank
% loss. At either singularity the NZSP trim equation
%
%   [ Phi - I   Gamma ; J   0 ] [x*; u*] = [0; y*]
%
% becomes singular and no set-point solution exists. Keeping
% sigma_min(J) bounded away from zero is therefore a hard requirement on
% the linearization pose, not a conditioning preference.
%
% NOTE: det(J) and the singular values of J are independent of theta1.
% Yawing the base applies an orthogonal transformation to the task space,
% which leaves singular values invariant. Pose sweeps may therefore fix
% theta1 = 0 without loss of generality.
%
% ORIENTATION IS NOT CONTROLLED. Three actuated degrees of freedom position
% the end effector in R^3 but cannot independently specify its attitude.
%
% See also: ARM3PARAMS, SELECTLINEARIZATIONPOSE

    arguments
        q double
        p (1,1) struct
    end

    q = q(:).';
    assert(numel(q) == 3, "arm3Jacobian: q must have 3 elements.");

    th1 = q(1);  th2 = q(2);  th3 = q(3);

    c1  = cos(th1);        s1  = sin(th1);
    c2  = cos(th2);        s2  = sin(th2);
    c23 = cos(th2 + th3);  s23 = sin(th2 + th3);

    l1 = p.l(1);  l2 = p.l(2);  l3 = p.l(3);

    % --- Forward kinematics --------------------------------------------
    rho = l2*c2  + l3*c23;                 % horizontal reach to E
    h   = l1 + l2*s2 + l3*s23;             % height of E

    pE = [rho*c1; rho*s1; h];

    % --- Partial derivatives of the reach -------------------------------
    drho_d2 = -(l2*s2 + l3*s23);           % d(rho)/d(theta2)
    drho_d3 = -l3*s23;                     % d(rho)/d(theta3)

    dh_d2   =  l2*c2 + l3*c23;             % == rho
    dh_d3   =  l3*c23;

    % --- Jacobian --------------------------------------------------------
    J = [ -rho*s1,   drho_d2*c1,   drho_d3*c1;
           rho*c1,   drho_d2*s1,   drho_d3*s1;
           0,        dh_d2,        dh_d3      ];

    % --- Determinant (closed form) ---------------------------------------
    if nargout > 2
        detJ = -rho * l2 * l3 * sin(th3);
    end

end
