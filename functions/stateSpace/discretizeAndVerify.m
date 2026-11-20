function R = discretizeAndVerify(sys, T, opts)
%DISCRETIZEANDVERIFY Zero-order-hold discretization with structural checks.
%
% Syntax:
%   R = discretizeAndVerify(sys, T)
%   R = discretizeAndVerify(sys, T, Verbose=false)
%
% Inputs:
%   sys - continuous-time ss object.
%   T   - sample period [s].
%
% Name-value options:
%   Verbose - (default true) print the tables.
%   Tol     - (default 1e-9) tolerance for "on the unit circle" and for
%             declaring two discrete eigenvalues coincident.
%
% Output:
%   R - struct with fields:
%       .sysd            discrete ss object (Phi, Gamma)
%       .T               sample period
%       .lamC, .lamD     continuous and discrete eigenvalues
%       .mapErr          max |exp(lamC*T) - lamD| after matching
%       .maxAbsZ         max |z|
%       .nOutside, .nOnCircle
%       .stability       string verdict
%       .pbhCtrbMin, .pbhObsvMin
%       .controllable, .observable
%       .ctrbRank, .obsvRank, .ctrbSvRatio, .obsvSvRatio
%       .minPairSep      smallest separation between discrete eigenvalues
%       .aliasPeriods    sample periods at which each complex pair WOULD
%                        alias, for the justification in the write-up
%       .aliasMargin     ratio of the smallest such period to T
%
% =========================================================================
% WHY "VERIFY" AND NOT "NOTE"
% =========================================================================
%
% Discretization can genuinely destroy controllability. Two distinct
% continuous eigenvalues map to the SAME discrete eigenvalue when
%
%   (lam_i - lam_j) * T = 2*pi*k*j,    k integer,
%
% which requires lam_i - lam_j to be purely imaginary -- so it can only
% happen between complex poles sharing a real part. A conjugate pair
% lam = sigma +/- j*wd aliases onto itself when
%
%   2*wd*T = 2*pi*k    =>    T = pi*k / wd.
%
% At such a pathological T the discrete system has a repeated eigenvalue
% where the continuous one had two, and the PBH rank can drop. This
% function computes those periods explicitly so the write-up can state the
% margin rather than asserting safety.
%
% A model with only REAL eigenvalues cannot alias at any T: real
% eigenvalues map monotonically through z = exp(lam*T) and never collide.
%
% =========================================================================
% DISCRETE STABILITY
% =========================================================================
%
% The criterion is |z| < 1, NOT Re(z) < 0. Mapping z = exp(lam*T):
%
%   lam < 0   ->  |z| < 1   inside the unit circle
%   lam = 0   ->  |z| = 1   ON the circle (marginal)
%   lam > 0   ->  |z| > 1   outside
%
% An articulated arm with a vertical base joint always has lam = 0 from
% the cyclic yaw coordinate, hence always has a discrete pole at exactly
% z = 1.
%
% =========================================================================
% NOTE ON RANK TESTS
% =========================================================================
%
% For small T, Phi = exp(A*T) is close to the identity and its
% off-diagonal entries are small. The Krylov controllability matrix can
% therefore be ill-conditioned for the same reason it was on larger
% models. PBH is used as the primary test; the Krylov ranks and their
% singular-value ratios are reported as a diagnostic so any numerical
% trouble is visible rather than hidden behind an integer.
%
% See also: C2D, ANALYZEOPENLOOP

    arguments
        sys ss
        T   (1,1) double {mustBePositive}
        opts.Verbose (1,1) logical = true
        opts.Tol     (1,1) double  = 1e-9
    end

    n2 = size(sys.A, 1);

    % --- Discretize -------------------------------------------------------
    sysd = c2d(sys, T, "zoh");
    Phi  = sysd.A;  Gam = sysd.B;  Cd = sysd.C;

    % --- Eigenvalue map ---------------------------------------------------
    lamC = eig(sys.A);
    lamD = eig(Phi);

    % Match exp(lamC*T) to lamD by nearest neighbour (eig ordering differs)
    predicted = exp(lamC*T);
    used = false(n2,1);
    mapErr = 0;
    matched = zeros(n2,1);
    for i = 1:n2
        d = abs(lamD - predicted(i));
        d(used) = Inf;
        [dm, j] = min(d);
        used(j) = true;
        matched(i) = lamD(j);
        mapErr = max(mapErr, dm);
    end

    absZ      = abs(lamD);
    nOutside  = nnz(absZ > 1 + opts.Tol);
    nOnCircle = nnz(abs(absZ - 1) <= opts.Tol);

    if nOutside > 0
        stability = "UNSTABLE (pole outside the unit circle)";
    elseif nOnCircle > 0
        stability = "marginally stable (pole on the unit circle)";
    else
        stability = "asymptotically stable";
    end

    % --- Aliasing analysis -------------------------------------------------
    % A conjugate pair sigma +/- j*wd aliases onto itself at T = pi*k/wd.
    wd = unique(round(abs(imag(lamC(abs(imag(lamC)) > opts.Tol))), 9));
    if isempty(wd)
        aliasPeriods = [];              % purely real spectrum: cannot alias
        aliasMargin  = Inf;
    else
        aliasPeriods = pi ./ wd(:).';   % k = 1 case, the smallest
        aliasMargin  = min(aliasPeriods) / T;
    end

    % Operational check: are the discrete eigenvalues still distinct?
    % NOTE: build the masked distance matrix by indexing the diagonal, NOT
    % by adding eye(n)*Inf -- that yields 0*Inf = NaN off the diagonal.
    dPair = abs(lamD - lamD.');
    dPair(1:n2+1:end) = Inf;
    minPairSep = min(dPair(:));

    % --- PBH on the discrete pair -----------------------------------------
    I2n  = eye(n2);
    pbhC = arrayfun(@(z) rank([Phi - z*I2n, Gam]), lamD);
    pbhO = arrayfun(@(z) rank([Phi - z*I2n; Cd]),  lamD);

    % --- Krylov, diagnostic only -------------------------------------------
    Cc = ctrb(Phi, Gam);   sC = svd(Cc);
    Oo = obsv(Phi, Cd);    sO = svd(Oo);

    % --- Assemble ----------------------------------------------------------
    R = struct("sysd",sysd, "T",T, "lamC",lamC, "lamD",lamD, ...
        "matched",matched, "mapErr",mapErr, ...
        "maxAbsZ",max(absZ), "nOutside",nOutside, "nOnCircle",nOnCircle, ...
        "stability",stability, ...
        "pbhCtrbMin",min(pbhC), "pbhObsvMin",min(pbhO), ...
        "controllable",min(pbhC)==n2, "observable",min(pbhO)==n2, ...
        "ctrbRank",rank(Cc), "obsvRank",rank(Oo), ...
        "ctrbSvRatio",min(sC)/max(sC), "obsvSvRatio",min(sO)/max(sO), ...
        "minPairSep",minPairSep, ...
        "aliasPeriods",aliasPeriods, "aliasMargin",aliasMargin);

    if ~opts.Verbose, return; end

    % --- Print --------------------------------------------------------------
    fprintf("\n=== Discretization: %s ===\n", sys.Name);
    fprintf("  T  = %.4g s   (f = %.1f Hz,  ws = %.1f rad/s)\n", ...
            T, 1/T, 2*pi/T);
    fprintf("  ws / |lam|max = %.1f\n", (2*pi/T)/max(abs(lamC)));

    fprintf("\n  -- Pole map  z = exp(lam*T) --\n");
    disp(table(lamC, matched, abs(matched), ...
         VariableNames=["lambda_cont","z_disc","abs_z"]));
    fprintf("  max |exp(lam*T) - z| = %.3e\n", mapErr);

    fprintf("\n  -- Discrete stability --\n");
    fprintf("  max |z|          : %.6f\n", R.maxAbsZ);
    fprintf("  outside circle   : %d\n", nOutside);
    fprintf("  on circle        : %d\n", nOnCircle);
    fprintf("  VERDICT          : %s\n", stability);

    fprintf("\n  -- Aliasing --\n");
    if isempty(aliasPeriods)
        fprintf("  Spectrum is purely real: aliasing is impossible at any T.\n");
    else
        fprintf("  damped frequencies wd : %s rad/s\n", mat2str(wd(:).',5));
        fprintf("  would alias at T      : %s s\n", mat2str(aliasPeriods,5));
        fprintf("  margin (T_alias / T)  : %.1f\n", aliasMargin);
    end
    fprintf("  min separation of discrete eigenvalues : %.3e\n", minPairSep);

    fprintf("\n  -- Structural properties (PBH) --\n");
    fprintf("  controllable : %s   (min rank %d / %d)\n", ...
            string(R.controllable), R.pbhCtrbMin, n2);
    fprintf("  observable   : %s   (min rank %d / %d)\n", ...
            string(R.observable),   R.pbhObsvMin, n2);

    fprintf("\n  -- Krylov rank (diagnostic only) --\n");
    fprintf("  ctrb rank %d / %d   (sv ratio %.3e)\n", ...
            R.ctrbRank, n2, R.ctrbSvRatio);
    fprintf("  obsv rank %d / %d   (sv ratio %.3e)\n", ...
            R.obsvRank, n2, R.obsvSvRatio);
    if R.ctrbSvRatio < 1e-12 || R.obsvSvRatio < 1e-12
        fprintf("  >> Krylov ranks are numerically unreliable. Trust PBH.\n");
    end
    fprintf("\n");

end
