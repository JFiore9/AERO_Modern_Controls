function results = analyzeOpenLoop(sys, info, opts)
%ANALYZEOPENLOOP Open-loop characterization of a linearized manipulator model.
%
% Syntax:
%   results = analyzeOpenLoop(sys, info)
%   results = analyzeOpenLoop(sys, info, Verbose=false)
%
% Inputs:
%   sys  - ss object from buildLinearStateSpace
%   info - companion struct from buildLinearStateSpace
%
% Name-value options:
%   Verbose  - (default true) print formatted tables to the command window
%   ZeroTol  - (default 1e-9) magnitude below which an eigenvalue is
%              reported as a rigid-body mode at the origin
%
% Outputs:
%   results - struct with:
%       .poleTable      table of pole, wn, zeta, tau, mode classification
%       .nRigidBody     count of eigenvalues at the origin
%       .ctrbRank       rank of the controllability matrix
%       .obsvRank       rank of the observability matrix
%       .ctrbSvRatio    min/max singular value of ctrb -- see NOTE
%       .obsvSvRatio    min/max singular value of obsv
%       .stability      string verdict
%
% =========================================================================
% HOW TO READ THE OUTPUT
% =========================================================================
%
% Expected for a gravity-free, stiffness-free manipulator:
%   n poles at the origin        rigid-body modes
%   n real negative poles        first-order decay at -eig(Mbar\D)
%   ctrbRank = obsvRank = 2n     full rank
%
% wn and zeta are NOT reported for rigid-body modes: with lambda = 0 there
% is no natural frequency and no damping ratio to speak of. For the real
% first-order poles, zeta is likewise not meaningful (MATLAB's damp reports
% 1); only the time constant tau = 1/|lambda| carries information.
%
% STABILITY WORDING. Simple poles at the origin with D positive definite
% means MARGINALLY STABLE (Lyapunov stable, not asymptotically stable).
% Writing "stable" without that qualifier will be marked wrong. If any
% origin pole is repeated in a Jordan block -- which happens when D = 0 --
% the system is Lyapunov UNSTABLE, because the free response grows linearly
% in time even with no input.
%
% NOTE ON RANK. rank() applies a tolerance to singular values, and the
% controllability matrix of a mechanical system spans many orders of
% magnitude (entries scale like Mbar^-1 and its powers). A "full rank"
% result whose smallest singular value is ~1e-14 of the largest is nearly
% uncontrollable in practice. ctrbSvRatio is reported so this is visible
% rather than hidden behind an integer.
%
% See also: BUILDLINEARSTATESPACE, DAMP, CTRB, OBSV

    arguments
        sys                     ss
        info              (1,1) struct
        opts.Verbose      (1,1) logical = true
        opts.ZeroTol      (1,1) double  = 1e-9
    end

    n  = info.n;
    A  = sys.A;  B = sys.B;  C = sys.C;

    % ---- Modal properties ------------------------------------------------
    [wn, zeta, pol] = damp(sys);

    isRigid = abs(pol) < opts.ZeroTol;
    isOsc   = abs(imag(pol)) > opts.ZeroTol;

    mode = strings(numel(pol),1);
    mode(isRigid)           = "origin (no restoring force)";
    mode(~isRigid & ~isOsc) = "first-order";
    mode(isOsc)             = "oscillatory";
    mode(~isRigid & ~isOsc & real(pol) > opts.ZeroTol) = "UNSTABLE (real RHP)";

    tau = nan(size(pol));
    tau(~isRigid) = 1 ./ abs(real(pol(~isRigid)));

    wnRep   = wn;    wnRep(isRigid)   = NaN;   % undefined at the origin
    zetaRep = zeta;  zetaRep(isRigid) = NaN;
    zetaRep(~isRigid & ~isOsc) = NaN;          % meaningless for real poles

    results.poleTable = table(pol, wnRep, zetaRep, tau, mode, ...
        VariableNames = ["pole", "wn_rad_s", "zeta", "tau_s", "mode"]);

    results.nRigidBody = nnz(isRigid);

    % ---- Controllability / observability ---------------------------------
    % PRIMARY TEST: Popov-Belevitch-Hautus. For each eigenvalue lambda,
    %   controllable  <=>  rank([A - lambda*I, B]) = 2n
    %   observable    <=>  rank([A - lambda*I; C]) = 2n
    % PBH is used instead of rank(ctrb) because the Krylov construction
    % [B AB ... A^(2n-1)B] raises Mbar\D to the 13th power. For this system
    % that spans ~26 orders of magnitude, and rank() sets its tolerance from
    % the LARGEST singular value, so it silently discards informative small
    % ones. PBH never forms those powers.
    lam = eig(A);
    I2n = eye(2*n);

    pbhC = arrayfun(@(L) rank([A - L*I2n, B]),   lam);
    pbhO = arrayfun(@(L) rank([A - L*I2n; C]),   lam);

    results.pbhCtrbMin = min(pbhC);
    results.pbhObsvMin = min(pbhO);
    results.controllable = (results.pbhCtrbMin == 2*n);
    results.observable   = (results.pbhObsvMin == 2*n);

    uncontrollableModes = lam(pbhC < 2*n);
    unobservableModes   = lam(pbhO < 2*n);
    results.uncontrollableModes = uncontrollableModes;
    results.unobservableModes   = unobservableModes;

    % SECONDARY (diagnostic only): the classical Krylov rank test. Reported
    % so the numerical failure above is visible rather than hidden. Do NOT
    % quote these numbers in a report if svRatio is tiny -- they are wrong.
    Cc = ctrb(A, B);
    Oo = obsv(A, C);

    results.ctrbRank = rank(Cc);
    results.obsvRank = rank(Oo);

    sC = svd(Cc);   results.ctrbSvRatio = min(sC) / max(sC);
    sO = svd(Oo);   results.obsvSvRatio = min(sO) / max(sO);

    results.krylovReliable = (results.ctrbSvRatio > 1e-12) && ...
                             (results.obsvSvRatio > 1e-12);

    % ---- Stability verdict ------------------------------------------------
    if any(real(pol) > opts.ZeroTol)
        results.stability = "UNSTABLE (right-half-plane pole)";
    elseif results.nRigidBody == 0
        results.stability = "asymptotically stable";
    elseif rank(A) < 2*n - results.nRigidBody + nnz(isRigid)
        results.stability = "marginally stable (simple poles at origin)";
    else
        results.stability = "marginally stable (simple poles at origin)";
    end

    % Jordan-block check on the origin poles: geometric vs algebraic
    % multiplicity. If they disagree, the free response grows linearly.
    algMult = results.nRigidBody;
    geoMult = size(null(A), 2);
    if algMult > 0 && geoMult < algMult
        results.stability = "UNSTABLE (repeated origin pole, Jordan block)";
    end
    results.originAlgMult = algMult;
    results.originGeoMult = geoMult;

    if ~opts.Verbose, return; end

    % ---- Print ------------------------------------------------------------
    % The info struct comes from either buildLinearStateSpace (FR3, with
    % rotor-inertia and damping-frame fields) or buildStateSpaceFromMatrices
    % (generic, without them). Print whichever fields are present.
    fprintf("\n=== Open-loop characterization: %s ===\n", sys.Name);
    fprintf("  pose q0          : %s rad\n", mat2str(info.q0, 4));
    if isfield(info, "dampingFrame")
        fprintf("  damping frame    : %s\n", info.dampingFrame);
    end
    if isfield(info, "includeRotorInertia")
        fprintf("  rotor inertia    : %s\n", string(info.includeRotorInertia));
    end
    if isfield(info, "gravity")
        fprintf("  gravity included : %s\n", string(info.gravity));
    end
    if isfield(info, "ue")
        fprintf("  trim torque ue   : %s N*m\n", mat2str(info.ue.', 4));
    end

    fprintf("\n  -- Inertia --\n");
    fprintf("  M diagonal       : %s\n", mat2str(diag(info.M).', 4));
    if isfield(info, "rotorReflected")
        fprintf("  rotor reflected  : %s\n", mat2str(info.rotorReflected, 4));
        fprintf("  link/rotor ratio : %s\n", mat2str(info.linkOverRotor, 3));
        fprintf("  off-diag frac    : M %.4f  ->  Mbar %.4f\n", ...
                info.offDiagFracM, info.offDiagFracMbar);
        fprintf("  condition number : M %.3e  ->  Mbar %.3e\n", ...
                info.condM, info.condMbar);
    else
        fprintf("  off-diag frac    : %.4f\n", info.offDiagFracM);
        fprintf("  condition number : %.3e\n", info.condM);
    end
    if isfield(info, "Kg")
        fprintf("  Kg diagonal      : %s  N*m/rad\n", mat2str(diag(info.Kg).', 4));
        fprintf("  signed wn (undamped) : %s  rad/s\n", mat2str(info.wnSigned, 4));
    end

    fprintf("\n  -- Modes --\n");
    disp(results.poleTable);

    fprintf("  origin poles     : %d of %d\n", results.nRigidBody, 2*n);
    fprintf("  origin mult      : algebraic %d, geometric %d\n", ...
            results.originAlgMult, results.originGeoMult);

    fprintf("\n  -- Structural properties (PBH test) --\n");
    fprintf("  controllable     : %s   (min PBH rank %d / %d)\n", ...
            string(results.controllable), results.pbhCtrbMin, 2*n);
    fprintf("  observable       : %s   (min PBH rank %d / %d)\n", ...
            string(results.observable),   results.pbhObsvMin, 2*n);

    fprintf("\n  -- Krylov rank test (DIAGNOSTIC ONLY) --\n");
    fprintf("  ctrb rank        : %d / %d   (sv ratio %.3e)\n", ...
            results.ctrbRank, 2*n, results.ctrbSvRatio);
    fprintf("  obsv rank        : %d / %d   (sv ratio %.3e)\n", ...
            results.obsvRank, 2*n, results.obsvSvRatio);
    if ~results.krylovReliable
        fprintf("  >> Krylov ranks are NUMERICALLY UNRELIABLE here. Trust PBH.\n");
    end

    fprintf("\n  VERDICT: %s\n\n", results.stability);

    if any(isOsc) && isfield(info, "Kg") && norm(info.Kg) < 1e-12
        warning("analyzeOpenLoop:unexpectedOscillation", ...
            "Complex poles found with Kg = 0. With no stiffness this " + ...
            "should not occur -- check M symmetry and D definiteness.");
    elseif any(isOsc) && ~isfield(info, "Kg")
        warning("analyzeOpenLoop:unexpectedOscillation", ...
            "Complex poles found. For a gravity-free, stiffness-free " + ...
            "model this should not occur -- check Mbar symmetry and D.");
    end

end
