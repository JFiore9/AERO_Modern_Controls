function [r, eps_at_r] = linearizationValidityRadius(q0, p, opts)
%LINEARIZATIONVALIDITYRADIUS Radius over which the linear model holds.
%
% Syntax:
%   r              = linearizationValidityRadius(q0, p)
%   [r, eps_at_r]  = linearizationValidityRadius(q0, p, Tol=0.10)
%
% Inputs:
%   q0 - (1x3) linearization pose [rad].
%   p  - parameter struct from arm3Params.
%
% Name-value options:
%   Tol      - (default 0.10) relative model-error threshold.
%   rMax     - (default pi/2) largest radius scanned [rad].
%   nR       - (default 60)  radii sampled.
%   nDir     - (default 200) random directions per radius.
%   Seed     - (default 0)   RNG seed, for reproducibility.
%
% Outputs:
%   r        - largest radius [rad] at which the worst-case model error
%              stays below Tol. Inf if Tol is never exceeded within rMax.
%   eps_at_r - worst-case error at that radius.
%
% =========================================================================
% THE ERROR MEASURE
% =========================================================================
%
%   eps(q) = ||M(q) - M(q0)|| / ||M(q0)||
%          + ||G(q) - G(q0) - Kg*dq|| / ||G(q0)||
%
% The first term measures how far the FROZEN mass matrix has drifted; the
% second measures the residual of the first-order gravity expansion. Both
% are exactly the approximations introduced by linearization, so eps is a
% direct measure of what the linear model is getting wrong.
%
% The Coriolis term does not appear. It is quadratic in qdot and vanishes
% identically at qdot = 0, so it contributes nothing to the linear model
% and nothing to its error at zero velocity. This radius therefore bounds
% the POSE deviation only; a separate bound would be needed for motion at
% appreciable speed.
%
% =========================================================================
% WHAT IT IS FOR
% =========================================================================
%
% The returned radius is the operating envelope over which a constant-gain
% controller designed at q0 is defensible. It also sets waypoint spacing
% for set-point sequencing: successive commands should stay inside r of
% the pose at which the gains were computed, or the gains should be
% re-derived (gain scheduling).
%
% Directions are sampled uniformly on the sphere and the WORST case over
% directions is reported, so r is conservative rather than typical.
%
% See also: SELECTLINEARIZATIONPOSE, ARM3MASSMATRIX, ARM3GRAVITY

    arguments
        q0   double
        p    (1,1) struct
        opts.Tol  (1,1) double = 0.10
        opts.rMax (1,1) double = pi/2
        opts.nR   (1,1) double = 60
        opts.nDir (1,1) double = 200
        opts.Seed (1,1) double = 0
    end

    q0 = q0(:).';
    assert(numel(q0) == 3, "linearizationValidityRadius: q0 must have 3 elements.");

    rs = rng(opts.Seed);                      % save and seed
    cleanup = onCleanup(@() rng(rs));         % restore on exit

    M0      = arm3MassMatrix(q0, p);
    [G0, ~] = arm3Gravity(q0, p);
    Kg0     = arm3GravityJacobian(q0, p);

    nM = norm(M0);
    nG = max(norm(G0), 1e-6);                 % guard a zero-gravity pose

    % Uniform directions on the sphere
    D = randn(opts.nDir, 3);
    D = D ./ vecnorm(D, 2, 2);

    rGrid = linspace(opts.rMax/opts.nR, opts.rMax, opts.nR);

    r        = Inf;
    eps_at_r = 0;

    for i = 1:opts.nR
        ri = rGrid(i);
        worst = 0;
        for k = 1:opts.nDir
            dq = ri * D(k,:);
            q  = q0 + dq;

            eM = norm(arm3MassMatrix(q, p) - M0) / nM;
            eG = norm(arm3Gravity(q, p) - G0 - Kg0*dq(:)) / nG;

            worst = max(worst, eM + eG);
        end

        if worst > opts.Tol
            if i == 1
                r = 0;
            else
                r = rGrid(i-1);
            end
            eps_at_r = worst;
            return;
        end
        eps_at_r = worst;
    end

end
