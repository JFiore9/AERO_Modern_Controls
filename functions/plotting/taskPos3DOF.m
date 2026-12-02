function dp = taskPos3DOF(y, qe, p)
% End-effector displacement from the linearization pose, by NONLINEAR
% forward kinematics, so linearization error shows up in the plots.
%   y  - logged output, columns 1-3 = joint perturbations [deg]
%   qe - (3x1) linearization pose [rad]
%   p  - parameter struct from arm3Params
%   dp - (N x 3) [dx dy dz] = pE(qe + dq) - pE(qe)  [m]
    [~, pe] = arm3Jacobian(qe, p);
    q  = qe(:).' + deg2rad(y(:,1:3));
    dp = zeros(size(q,1), 3);
    for k = 1:size(q,1)
        [~, pk]  = arm3Jacobian(q(k,:), p);
        dp(k,:) = (pk - pe).';
    end
end
