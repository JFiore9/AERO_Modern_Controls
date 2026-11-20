function R = modalDecomposition(sys, opts)
%MODALDECOMPOSITION Real modal form of a state-space model.
%
% Syntax:
%   R = modalDecomposition(sys)
%   R = modalDecomposition(sys, Verbose=true)
%
% Input:
%   sys - ss object.
%
% Name-value options:
%   Verbose - (default false) print the diagnostics.
%   Tol     - (default 1e-10 relative) threshold for treating an
%             eigenvalue as real.
%
% Output:
%   R - struct with fields:
%       .V, .lam       raw eigenvectors and eigenvalues from eig
%       .Mrs, .Lamrs   real modal matrix and block-diagonal eigenvalue
%                      matrix (via cdf2rdf)
%       .Am, .Bm, .Cm  modal state, input and output matrices
%       .condMrs       conditioning of the modal transformation
%       .residual      ||A*Mrs - Mrs*Lamrs||
%       .offDiagRel    ||Am - diag(diag(Am))|| / ||Lamrs||
%       .posFrac,.velFrac  per-mode split between position and velocity
%       .domState      index of the dominant state in each mode
%
% =========================================================================
% NORMALIZATION
% =========================================================================
%
% Eigenvectors are scaled so the LARGEST-MAGNITUDE entry of each is exactly
% 1 (for a complex pair, exactly 1+0j). Every other entry then reads as a
% fraction of the dominant component, which is what makes Bm interpretable
% as control effect per mode.
%
% Dividing by the complex value c rather than by |c| is deliberate: it
% rotates the whole vector so the dominant entry is real positive, pinning
% down the otherwise arbitrary phase. The conjugate partner is divided by
% conj(c) to keep the pair conjugate, which cdf2rdf requires.
%
% =========================================================================
% INTERPRETATION, AND ONE TRAP
% =========================================================================
%
% In modal coordinates z = Mrs\x each mode evolves independently,
% zdot_i = lambda_i * z_i. Rows of Bm give the control effect of each input
% on each mode; columns of Cm are the mode shapes seen at the output.
%
% TRAP: eigenvectors are unique only when their eigenvalues are DISTINCT.
% For a repeated eigenvalue, eig returns an arbitrary basis of that
% eigenspace and the corresponding rows of Bm depend on a numerical
% accident, not on physics. Check R.lam for repeats before reading modal
% participation. A single pole at the origin is fine; several are not.
%
% Always check condMrs and residual. Eigenvectors of a strongly non-normal
% A can be ill-conditioned even when the eigenvalues are well separated,
% and the modal form is then numerically meaningless.
%
% See also: ANALYZEOPENLOOP, CDF2RDF, EIG

    arguments
        sys ss
        opts.Verbose (1,1) logical = false
        opts.Tol     (1,1) double  = 1e-10
    end

    A = sys.A;  B = sys.B;  C = sys.C;
    nx = size(A,1);
    n  = nx/2;

    [V, Lam] = eig(A);
    lam = diag(Lam);
    tol = opts.Tol * max(abs(lam));

    % --- Dominant-entry normalization ------------------------------------
    Vd = V;
    k  = 1;
    while k <= numel(lam)
        [~, i] = max(abs(Vd(:,k)));
        c = Vd(i,k);
        if abs(imag(lam(k))) < tol                 % real eigenvalue
            Vd(:,k) = real(Vd(:,k)/c);
            k = k + 1;
        else                                       % conjugate pair
            assert(k+1 <= numel(lam) && abs(lam(k+1) - conj(lam(k))) < max(tol,1e-9), ...
                   "modalDecomposition: expected adjacent conjugate pair at index %d.", k);
            Vd(:,k)   = Vd(:,k)/c;
            Vd(:,k+1) = Vd(:,k+1)/conj(c);
            k = k + 2;
        end
    end

    % --- Real modal form ---------------------------------------------------
    [Mrs, Lamrs] = cdf2rdf(Vd, Lam);

    Am = Mrs \ A * Mrs;
    Bm = Mrs \ B;
    Cm = C * Mrs;

    % --- Diagnostics -------------------------------------------------------
    residual   = norm(A*Mrs - Mrs*Lamrs);
    offDiagRel = norm(Am - diag(diag(Am))) / max(norm(Lamrs), 1);

    Vn      = Vd ./ vecnorm(Vd);
    posFrac = vecnorm(Vn(1:n,     :)).';
    velFrac = vecnorm(Vn(n+1:end, :)).';
    [~, domState] = max(abs(Vn), [], 1);

    % --- Repeated-eigenvalue warning --------------------------------------
    % Pairwise distances rather than uniquetol: uniquetol rejects complex
    % input, and any pose with an oscillatory mode has complex eigenvalues.
    scale  = max(max(abs(lam)), 1);
    dPair  = abs(lam - lam.');
    nRepeat = nnz(triu(dPair < 1e-8*scale, 1));
    if nRepeat > 0
        warning("modalDecomposition:repeatedEigenvalue", ...
            "%d eigenvalue pair(s) coincide to within tolerance. Modal " + ...
            "participation for those modes depends on an arbitrary basis " + ...
            "choice and should not be interpreted.", nRepeat);
    end

    R = struct("V",V, "lam",lam, "Mrs",Mrs, "Lamrs",Lamrs, ...
               "Am",Am, "Bm",Bm, "Cm",Cm, ...
               "condMrs",cond(Mrs), "residual",residual, ...
               "offDiagRel",offDiagRel, ...
               "posFrac",posFrac, "velFrac",velFrac, ...
               "domState",domState.');

    if opts.Verbose
        fprintf("\n  -- Modal decomposition --\n");
        fprintf("  cond(Mrs)        = %.4e\n", R.condMrs);
        fprintf("  ||A*Mrs-Mrs*L||  = %.4e\n", R.residual);
        fprintf("  rel off-diag(Am) = %.4e\n", R.offDiagRel);
        if R.offDiagRel > 1e-10
            fprintf("  >> Am is not cleanly diagonal. Check cond(Mrs).\n");
        end
        disp(table((1:nx).', lam, posFrac, velFrac, domState.', ...
             VariableNames=["mode","eigenvalue","posFrac","velFrac","domState"]));
    end

end
