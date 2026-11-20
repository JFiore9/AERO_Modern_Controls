function robot = buildArm3Tree(p)
%BUILDARM3TREE Construct a rigidBodyTree for the 3-DOF articulated arm.
%
% Syntax:
%   robot = buildArm3Tree(arm3Params())
%   robot = buildArm3Tree(arm3Params(m_p=2.0))
%
% Builds the numerical model used to cross-validate the hand-derived
% dynamics. This function and arm3MassMatrix/arm3Gravity compute the same
% physical quantities by completely different routes: this one through
% MATLAB's recursive Newton-Euler implementation from link geometry, the
% others from the closed-form Lagrangian result. Agreement between them
% validates the algebra AND this tree construction simultaneously.
%
% Input:
%   p - parameter struct from arm3Params.
%
% Output:
%   robot - rigidBodyTree with DataFormat "row" and Gravity [0 0 -g].
%
% =========================================================================
% JOINT AXIS CONVENTION -- READ BEFORE CHANGING
% =========================================================================
%
% Joints 2 and 3 use JointAxis = [0 -1 0], NOT [0 1 0].
%
% A right-handed rotation about +y sends x-hat toward -z-hat, i.e. it
% pitches the link DOWN. The hand derivation defines theta2 as measured up
% from horizontal, with
%
%   b1-hat = cos(theta2)*a1-hat + sin(theta2)*a3-hat,
%
% which tips a1-hat toward +a3-hat and is therefore rotation about -a2-hat.
% Setting JointAxis = [0 -1 0] reproduces this: the child frame's x-axis,
% expressed in the parent, becomes [cos(theta); 0; sin(theta)].
%
% If this sign is flipped, M(q) still matches (kinetic energy is quadratic
% in omega) but G(q) comes out with the wrong sign, and run_01 will fail
% on V2 while passing V1. That asymmetry is the diagnostic.
%
% =========================================================================
% INERTIA TENSOR CONVENTION -- READ BEFORE CHANGING
% =========================================================================
%
% MATLAB's rigidBody.Inertia is [Ixx Iyy Izz Iyz Ixz Ixy] about the BODY
% FRAME ORIGIN, expressed in the body frame. It is NOT about the center of
% mass. MATLAB does not apply parallel axis internally -- CenterOfMass is
% used for gravity and for the spatial-inertia coupling blocks, but the
% rotational block is taken as given.
%
% The parallel-axis shift from COM to frame origin is
%
%   I_origin = I_com + m * ( (c'*c)*eye(3) - c*c' ),   c = CenterOfMass.
%
% For these cylinders that works out to exactly the J-constants already in
% the parameter struct:
%
%   link 1 (COM at [0 0 l1/2], axis +z):
%       [ (1/4)m1 R1^2 + (1/3)m1 l1^2 ,  same ,  A1 ]
%   link 2 (COM at [l2/2 0 0], axis +x):
%       [ A2 ,  J2 ,  J2 ]        with J2 = (1/4)m2 R2^2 + (1/3)m2 l2^2
%   link 3 (COM at [l3/2 0 0], axis +x):
%       [ A3 ,  Q3 ,  Q3 ]        with Q3 = (1/4)m3 R3^2 + (1/3)m3 l3^2
%
% i.e. the transverse moment about the link's INBOARD END.
%
% The payload's frame origin IS its COM, so no shift applies there.
%
% DIAGNOSTIC: supplying COM inertias here makes V1 fail while V2 still
% passes, because gravity depends only on mass and COM position.
%
% Note also that the axial moment goes in a different slot per link. Link 1
% is a vertical cylinder (symmetry axis = body z), so A1 sits in Izz. Links
% 2 and 3 extend along their body x-axis, so A2 and A3 sit in Ixx.
%
% See also: ARM3PARAMS, ARM3MASSMATRIX, ARM3GRAVITY

    arguments
        p (1,1) struct
    end

    robot = rigidBodyTree(DataFormat="row");
    robot.Gravity = [0 0 -p.g];

    % Transverse moments about each link's INBOARD END (parallel-axis
    % shifted from the COM). See the convention note above.
    J1end = 0.25*p.m(1)*p.R(1)^2 + (1/3)*p.m(1)*p.l(1)^2;
    J2end = 0.25*p.m(2)*p.R(2)^2 + (1/3)*p.m(2)*p.l(2)^2;   % == p.J2
    J3end = 0.25*p.m(3)*p.R(3)^2 + (1/3)*p.m(3)*p.l(3)^2;   % == p.Q when m_p = 0

    % =====================================================================
    % Link 1 -- vertical base link, yaw only
    %   Frame A. Origin at O. Cylinder extends along +z to height l1.
    % =====================================================================
    b1 = rigidBody("link1");
    j1 = rigidBodyJoint("joint1", "revolute");
    j1.JointAxis = [0 0 1];                             % a3-hat (vertical)
    setFixedTransform(j1, trvec2tform([0 0 0]));        % joint at O
    j1.PositionLimits = p.lim(1,:);
    b1.Joint = j1;

    b1.Mass         = p.m(1);
    b1.CenterOfMass = [0, 0, p.l(1)/2];
    b1.Inertia      = [J1end, J1end, p.A(1), 0, 0, 0];  % about O, axial in Izz
    addBody(robot, b1, robot.BaseName);

    % =====================================================================
    % Link 2 -- upper arm
    %   Frame B. Origin at shoulder A, height l1. Extends along +x.
    % =====================================================================
    b2 = rigidBody("link2");
    j2 = rigidBodyJoint("joint2", "revolute");
    j2.JointAxis = [0 -1 0];                            % -a2-hat (see above)
    setFixedTransform(j2, trvec2tform([0 0 p.l(1)]));   % joint at A
    j2.PositionLimits = p.lim(2,:);
    b2.Joint = j2;

    b2.Mass         = p.m(2);
    b2.CenterOfMass = [p.l(2)/2, 0, 0];
    b2.Inertia      = [p.A(2), J2end, J2end, 0, 0, 0];  % about A, axial in Ixx
    addBody(robot, b2, "link1");

    % =====================================================================
    % Link 3 -- forearm
    %   Frame C. Origin at elbow B, distance l2 along b1-hat. Extends +x.
    % =====================================================================
    b3 = rigidBody("link3");
    j3 = rigidBodyJoint("joint3", "revolute");
    j3.JointAxis = [0 -1 0];                            % -b2-hat
    setFixedTransform(j3, trvec2tform([p.l(2) 0 0]));   % joint at B
    j3.PositionLimits = p.lim(3,:);
    b3.Joint = j3;

    b3.Mass         = p.m(3);
    b3.CenterOfMass = [p.l(3)/2, 0, 0];
    b3.Inertia      = [p.A(3), J3end, J3end, 0, 0, 0];  % about B, axial in Ixx
    addBody(robot, b3, "link2");

    % =====================================================================
    % End-effector frame -- massless, at the tip E
    % =====================================================================
    bE = rigidBody("eeFrame");
    jE = rigidBodyJoint("jointE", "fixed");
    setFixedTransform(jE, trvec2tform([p.l(3) 0 0]));
    bE.Joint = jE;
    bE.Mass  = 0;
    bE.Inertia = zeros(1,6);
    addBody(robot, bE, "link3");

    % =====================================================================
    % Payload -- rigid body on the forearm axis, distance l_p from B
    %   Assumption A6: COM on the forearm axis, principal axes aligned
    %   with frame C. This preserves the block-diagonal structure of M(q).
    % =====================================================================
    if p.m_p > 0
        bp = rigidBody("payload");
        jp = rigidBodyJoint("jointP", "fixed");
        setFixedTransform(jp, trvec2tform([p.l_p 0 0]));
        bp.Joint = jp;

        bp.Mass         = p.m_p;
        bp.CenterOfMass = [0, 0, 0];                    % frame origin IS the COM
        bp.Inertia      = [p.I_p(1), p.I_p(2), p.I_p(3), 0, 0, 0];
        addBody(robot, bp, "link3");
    end

end
