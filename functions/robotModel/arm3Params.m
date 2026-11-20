function p = arm3Params(opts)
%ARM3PARAMS Physical and derived parameters for the 3-DOF articulated arm.
%
% Syntax:
%   p = arm3Params()
%   p = arm3Params(m_p=2.0, l_p=0.35, I_p=[0.01 0.01 0.01])
%   p = arm3Params(d=[0.5 0.5 0.5])
%
% This is the SINGLE SOURCE OF TRUTH for every physical quantity in the
% model. No parameter is typed anywhere else. Both the hand-derived
% dynamics functions (arm3MassMatrix, arm3Gravity, arm3Coriolis) and the
% numerical rigidBodyTree model (buildArm3Tree) read from this struct, so
% the cross-validation in run_01_validateDynamics compares two independent
% computations of the SAME parameters.
%
% Name-value options:
%   m_p  - payload mass [kg].                       Default 0 (no payload).
%   l_p  - payload COM distance from elbow B along c1-hat [m].
%          Default: l(3) when m_p > 0, else 0.
%   I_p  - payload principal inertia about its own COM, expressed in the
%          forearm frame C: [I_p1 I_p2 I_p3] [kg*m^2]. Default [0 0 0].
%   d    - viscous joint friction coefficients [N*m*s/rad]. Default
%          0.5*[1 1 1] (ASSUMED -- see note below).
%
% =========================================================================
% GEOMETRY AND CONVENTIONS
% =========================================================================
%
%   q = [theta1; theta2; theta3]
%
%   theta1 : base yaw about the vertical axis a3-hat = n3-hat
%   theta2 : shoulder pitch, measured from horizontal, POSITIVE RAISES
%   theta3 : elbow pitch, measured from the extension of link 2
%
% Link 1 is a vertical cylinder from O to the shoulder A at height l(1).
% It only yaws; it never pitches. Links 2 and 3 extend along b1-hat and
% c1-hat respectively.
%
% Angular velocity convention (see problem definition, Sec. 3.3):
%   w_A/N = +dtheta1 * a3-hat
%   w_B/A = -dtheta2 * a2-hat
%   w_C/B = -dtheta3 * b2-hat
%
% The negative signs follow from the basis relation
% b1-hat = cos(theta2)*a1-hat + sin(theta2)*a3-hat, which tips a1-hat
% toward +a3-hat and therefore corresponds to rotation about -a2-hat.
% buildArm3Tree encodes this as JointAxis = [0 -1 0] on joints 2 and 3.
%
% =========================================================================
% PARAMETER SOURCES
% =========================================================================
%
% Link lengths, radii and masses are CHOSEN to be representative of a
% collaborative manipulator in the 3 kg payload class, using the Franka
% Research 3 as a scale reference. They are not taken from any specific
% robot. Links are modeled as uniform solid cylinders so that the inertia
% tensors follow in closed form and the mass matrix can be verified
% analytically against an independently constructed numerical model.
%
% Viscous friction d is ASSUMED. No identified value exists for an
% idealized arm. Because D_v sets every non-zero open-loop eigenvalue, the
% open-loop analysis should be reported over a range of d rather than at a
% single value. For a physical system these coefficients would be obtained
% by constant-velocity identification, not from manufacturer datasheets,
% which report only lumped no-load values at rated conditions.
%
% Coulomb friction is omitted: sgn(qdot) is discontinuous precisely at the
% equilibrium velocity qdot_e = 0 and cannot be linearized.
%
% Actuators are modeled as ideal massless torque sources. Rotor inertia
% (the reflected term N^2*J_m) and stator reaction are neglected.
% Inter-link inertial coupling is NOT affected by this and is retained in
% full through the off-diagonal entries of M(q).
%
% See also: BUILDARM3TREE, ARM3MASSMATRIX, ARM3GRAVITY, ARM3CORIOLIS

    arguments
        opts.m_p (1,1) double {mustBeNonnegative} = 0
        opts.l_p (1,1) double = NaN      % NaN = "use default"; checked below
        opts.I_p (1,3) double {mustBeNonnegative} = [0 0 0]
        opts.d   (1,3) double {mustBeNonnegative} = [0.5 0.5 0.5]
    end

    % ---------------------------------------------------------------------
    % Base physical parameters
    % ---------------------------------------------------------------------
    p.nJoints = 3;
    p.g = 9.81;                                 % [m/s^2]

    p.l = [0.33, 0.32, 0.30];                   % link lengths     [m]
    p.R = [0.06, 0.05, 0.04];                   % link radii       [m]
    p.m = [4.00, 3.00, 2.00];                   % link masses      [kg]

    % Joint position limits [rad]. Chosen to be physically plausible and
    % to keep theta3 away from the exact elbow singularity at 0 and +/-pi.
    p.lim = [ -pi,      pi;                     % theta1 (base yaw)
              -pi/2,    pi/2;                   % theta2 (shoulder)
              -2.80,    2.80 ];                 % theta3 (elbow)

    % ---------------------------------------------------------------------
    % Payload
    % ---------------------------------------------------------------------
    p.m_p = opts.m_p;
    if isnan(opts.l_p)
        if p.m_p > 0
            p.l_p = p.l(3);                     % default: at the tip E
        else
            p.l_p = 0;
        end
    else
        p.l_p = opts.l_p;
    end
    mustBeNonnegative(p.l_p);
    p.I_p = opts.I_p;                           % [I_p1 I_p2 I_p3]

    % ---------------------------------------------------------------------
    % Viscous friction
    % ---------------------------------------------------------------------
    p.d  = opts.d;
    p.Dv = diag(p.d);

    % ---------------------------------------------------------------------
    % Derived inertia groupings (problem definition Eq. 34)
    %   A_i : axial moment of link i about its own symmetry axis
    %   J_2 : transverse moment of link 2 about the SHOULDER A
    %   J_3 : transverse moment of link 3 about its OWN CENTER OF MASS
    % ---------------------------------------------------------------------
    p.A = 0.5 * p.m .* p.R.^2;                              % [A1 A2 A3]
    p.J2 = 0.25*p.m(2)*p.R(2)^2 + (1/3) *p.m(2)*p.l(2)^2;
    p.J3 = 0.25*p.m(3)*p.R(3)^2 + (1/12)*p.m(3)*p.l(3)^2;

    % ---------------------------------------------------------------------
    % Collected constants (problem definition Eq. 37-41, with payload)
    % ---------------------------------------------------------------------
    p.P = p.J2 + (p.m(3) + p.m_p)*p.l(2)^2;

    p.Q = p.J3 + 0.25*p.m(3)*p.l(3)^2 ...
        + p.I_p(2) + p.m_p*p.l_p^2;

    p.S = 0.5*p.m(3)*p.l(2)*p.l(3) + p.m_p*p.l(2)*p.l_p;

    p.N2 = p.g * (0.5*p.m(2) + p.m(3) + p.m_p) * p.l(2);

    p.N3 = p.g * (0.5*p.m(3)*p.l(3) + p.m_p*p.l_p);

    % Sanity: Q is link 3's transverse moment about the ELBOW B (parallel
    % axis from its COM), plus the payload contribution. With no payload,
    % Q = (1/4)*m3*R3^2 + (1/3)*m3*l3^2.
    if p.m_p == 0
        Qcheck = 0.25*p.m(3)*p.R(3)^2 + (1/3)*p.m(3)*p.l(3)^2;
        assert(abs(p.Q - Qcheck) < 1e-12, ...
            "arm3Params: Q failed its parallel-axis consistency check.");
    end

end
