function [M, Izz, dIzz] = arm3MassMatrix(q, p)
%ARM3MASSMATRIX Hand-derived mass matrix for the 3-DOF articulated arm.
%
% Syntax:
%   M                = arm3MassMatrix(q, p)
%   [M, Izz]         = arm3MassMatrix(q, p)
%   [M, Izz, dIzz]   = arm3MassMatrix(q, p)
%
% Inputs:
%   q - (1x3) or (3x1) joint configuration [theta1 theta2 theta3] [rad].
%       theta1 does not appear; it is a cyclic coordinate.
%   p - parameter struct from arm3Params.
%
% Outputs:
%   M    - (3x3) mass matrix [kg*m^2], symmetric positive definite.
%   Izz  - scalar yaw inertia, M(1,1).
%   dIzz - (1x2) [dIzz/dtheta2, dIzz/dtheta3], needed by arm3Coriolis.
%
% =========================================================================
% RESULT
% =========================================================================
%
%        | Izz(th2,th3)        0              0        |
%   M =  |      0        P+Q+2*S*c3      Q+S*c3        |
%        |      0          Q+S*c3            Q         |
%
% with
%
%   Izz = A1 + A2*s2^2 + J2*c2^2 + A3*s23^2 + J3*c23^2 + m3*rho^2
%             + Ip1*s23^2 + Ip3*c23^2 + mp*rho_p^2
%
%   rho   = l2*c2 + (l3/2)*c23      (horizontal reach to link 3 COM)
%   rho_p = l2*c2 + lp*c23          (horizontal reach to payload COM)
%
% =========================================================================
% WHY M IS BLOCK DIAGONAL
% =========================================================================
%
% Base yaw produces a purely AZIMUTHAL velocity contribution, orthogonal to
% the in-plane motion driven by theta2 and theta3. Writing any point as
% r = rho*a1-hat + h*a3-hat gives
%
%   |rdot|^2 = rhodot^2 + rho^2*theta1dot^2 + hdot^2,
%
% in which no theta1dot*theta2dot or theta1dot*theta3dot cross term can
% appear. Hence M(1,2) = M(1,3) = 0 EXACTLY, for every configuration.
%
% This is inertial decoupling only. Yaw and pitch remain VELOCITY-coupled
% through the Coriolis matrix, whose (1,2) and (1,3) entries are non-zero:
% extending the arm while the base rotates slows the rotation. See
% arm3Coriolis.
%
% The lower-right 2x2 block is the planar two-link mass matrix and depends
% on theta3 alone -- base yaw does not influence it.
%
% See also: ARM3PARAMS, ARM3GRAVITY, ARM3CORIOLIS, BUILDARM3TREE

    arguments
        q double
        p (1,1) struct
    end

    q = q(:).';
    assert(numel(q) == 3, "arm3MassMatrix: q must have 3 elements.");

    th2 = q(2);
    th3 = q(3);

    c2  = cos(th2);        s2  = sin(th2);
    c3  = cos(th3);        s3  = sin(th3);         %#ok<NASGU>
    c23 = cos(th2 + th3);  s23 = sin(th2 + th3);

    l2 = p.l(2);  l3 = p.l(3);
    m3 = p.m(3);
    mp = p.m_p;   lp = p.l_p;

    % --- Horizontal reaches -------------------------------------------
    rho   = l2*c2 + 0.5*l3*c23;         % to link 3 COM
    rho_p = l2*c2 + lp *c23;            % to payload COM

    % --- Yaw inertia ---------------------------------------------------
    Izz = p.A(1) ...
        + p.A(2)*s2^2  + p.J2*c2^2 ...
        + p.A(3)*s23^2 + p.J3*c23^2 + m3*rho^2 ...
        + p.I_p(1)*s23^2 + p.I_p(3)*c23^2 + mp*rho_p^2;

    % --- Assemble ------------------------------------------------------
    M22 = p.P + p.Q + 2*p.S*cos(th3);
    M23 = p.Q + p.S*cos(th3);
    M33 = p.Q;

    M = [ Izz,   0,     0;
            0,  M22,   M23;
            0,  M23,   M33 ];

    % --- Derivatives of Izz (problem definition Eq. 51-52) -------------
    if nargout > 2
        dIzz2 = (p.A(2) - p.J2)*sin(2*th2) ...
              + (p.A(3) - p.J3)*sin(2*(th2+th3)) ...
              - 2*m3*rho*(l2*s2 + 0.5*l3*s23) ...
              + (p.I_p(1) - p.I_p(3))*sin(2*(th2+th3)) ...
              - 2*mp*rho_p*(l2*s2 + lp*s23);

        dIzz3 = (p.A(3) - p.J3)*sin(2*(th2+th3)) ...
              - m3*rho*l3*s23 ...
              + (p.I_p(1) - p.I_p(3))*sin(2*(th2+th3)) ...
              - 2*mp*rho_p*lp*s23;

        dIzz = [dIzz2, dIzz3];
    end

end
