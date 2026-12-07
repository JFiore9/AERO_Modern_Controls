function R = closedLoopAnalysis(W, kind, opts)
%CLOSEDLOOPANALYSIS Closed-loop characterization of one discrete LQ design.
%
% Syntax:
%   R = closedLoopAnalysis(W, kind)
%   R = closedLoopAnalysis(W, kind, Verbose=false)
%   R = closedLoopAnalysis(W, kind, XiTex=["\xi_\rho","\xi_{\theta_1}","\xi_z"])
%          (LaTeX names of the three integrator states; default xi_1..xi_3)
%
% Inputs:
%   W    - struct of the controller script's workspace after it has run
%          (see run_05_closedLoop). Uses A_aug, B_aug, K, E, T_s, Q, R and,
%          where the design has them, H, D, Qi, S.
%   kind - "SDR" | "NZSP" | "PI_SDR" | "PI_NZSP" | "PI_CRW_NZSP"
%
% Output:
%   R - struct with fields:
%       .kind, .T, .n            design type, sample period, state count
%       .PHI, .GAM, .PHIcl       discrete design model and PHI - GAM*K
%       .K                       gain matrix (m x n)
%       .z, .s                   closed-loop poles and s = ln(z)/T
%       .wn, .zeta, .tau         continuous-equivalent characteristics
%       .V                       right eigenvectors (columns, same order as z)
%       .P                       participation factors, columns sum to 1
%       .dom                     index of the most-participating state
%       .stateTex, .inputTex     LaTeX names of the states and inputs
%       .blocks, .inBlock        LaTeX names of the 3-vector state blocks and input
%       .weights                 table: Matrix, Variable, Value
%       .maxAbsZ, .stable        stability summary
%
% =========================================================================
% WHAT IS COMPUTED
% =========================================================================
% The gain K comes from lqrdjv on the continuous augmented model (A, B),
% discretized by zero-order hold at T. The closed loop is therefore
%
%   x[k+1] = (PHI - GAM*K) x[k],     [PHI, GAM] = c2d(A, B, T)
%
% and its poles must match E returned by lqrdjv (checked below).
% Continuous equivalents use s = ln(z)/T. A real pole with z < 0 has no
% continuous counterpart: its s has imaginary part pi/T (it alternates
% sign every sample).
%
% Dominant state: the participation factor p_ki = |V(k,i) * Vinv(i,k)| is
% independent of the units of each state, unlike the eigenvector entries
% themselves (which mix rad, rad/s, N*m and rad*s), so it is used to name
% the state each mode lives in.
%
% Augmented models, matching the controller files:
%   SDR, NZSP      x = [dtheta; dtheta_dot; dtau]              u = dtau_c
%   PI_SDR/NZSP    x = [dtheta; dtheta_dot; dtau; xi]          u = dtau_c
%   PI_CRW_NZSP    x = [dtheta; dtheta_dot; dtau; dtau_c; xi]  u = dtau_c_dot
% with xi the integrated error of H*x (joint angles, or task coordinates).
%
% See also: LQRDJV, RUN_05_CLOSEDLOOP, WRITECLOSEDLOOPTEX

    arguments
        W                 (1,1) struct
        kind              (1,1) string
        opts.Verbose      (1,1) logical = true
        opts.XiTex        (1,3) string  = compose("\\xi_%d", 1:3)
    end

    A = W.A_aug;  B = W.B_aug;
    n0 = size(A,1);  m = size(B,2);
    base = [compose("\\delta\\theta_%d", 1:3), ...
            compose("\\delta\\dot\\theta_%d", 1:3), ...
            compose("\\delta\\tau_%d", 1:3)];
    xi   = opts.XiTex;
    uC   = compose("\\delta\\tau_{c,%d}", 1:3);
    uDot = compose("\\dot\\tau_{c,%d}", 1:3);
    % Block names (each block holds joints 1-3), for the state definition
    bTh = "\delta\bm{\theta}";  bThD = "\delta\dot{\bm{\theta}}";
    bTau = "\delta\bm{\tau}";   bTauC = "\delta\bm{\tau}_c";  bXi = "\bm{\xi}";

    Qd = diag(W.Q);  Rd = diag(W.R);
    wMat = strings(0,1); wVar = strings(0,1); wVal = zeros(0,1);

    switch kind
        case {"SDR", "NZSP"}
            Aa = A;  Ba = B;
            stateTex = base;  inputTex = uC;
            blocks = [bTh, bThD, bTau];  inBlock = bTauC;
            [wMat, wVar, wVal] = addW(wMat, wVar, wVal, "Q", base, Qd);
            [wMat, wVar, wVal] = addW(wMat, wVar, wVal, "R", uC, Rd);

        case {"PI_SDR", "PI_NZSP"}
            p  = size(W.H,1);
            Aa = [A, zeros(n0,p); W.H, zeros(p,p)];
            Ba = [B; zeros(p,m)];
            stateTex = [base, xi];  inputTex = uC;
            blocks = [bTh, bThD, bTau, bXi];  inBlock = bTauC;
            [wMat, wVar, wVal] = addW(wMat, wVar, wVal, "Q", base, Qd);
            [wMat, wVar, wVal] = addW(wMat, wVar, wVal, "Q_I", xi, diag(W.Qi));
            [wMat, wVar, wVal] = addW(wMat, wVar, wVal, "R", uC, Rd);

        case "PI_CRW_NZSP"
            p  = size(W.H,1);
            Aa = [A,             B,            zeros(n0,p);
                  zeros(m,n0),   zeros(m,m),   zeros(m,p);
                  W.H,           W.D,          zeros(p,p)];
            Ba = [zeros(n0,m); eye(m); zeros(p,m)];
            stateTex = [base, uC, xi];  inputTex = uDot;
            blocks = [bTh, bThD, bTau, bTauC, bXi];  inBlock = "\dot{\bm{\tau}}_c";
            [wMat, wVar, wVal] = addW(wMat, wVar, wVal, "Q", base, Qd);
            [wMat, wVar, wVal] = addW(wMat, wVar, wVal, "R", uC, Rd);
            [wMat, wVar, wVal] = addW(wMat, wVar, wVal, "Q_I", xi, diag(W.Qi));
            [wMat, wVar, wVal] = addW(wMat, wVar, wVal, "S", uDot, diag(W.S));

        otherwise
            error("closedLoopAnalysis:kind", "Unknown controller kind ""%s"".", kind);
    end

    % All weights in the files are diagonal; say so if that ever changes.
    mats = {W.Q, W.R};
    if isfield(W, "Qi"), mats{end+1} = W.Qi; end
    if isfield(W, "S") && kind == "PI_CRW_NZSP", mats{end+1} = W.S; end
    for k = 1:numel(mats)
        if nnz(mats{k} - diag(diag(mats{k}))) > 0
            warning("closedLoopAnalysis:offDiagonal", ...
                    "%s: a weighting matrix has off-diagonal terms; only the diagonal is tabulated.", kind);
        end
    end

    % ---- Closed loop ------------------------------------------------------
    T = W.T_s;
    [PHI, GAM] = c2d(Aa, Ba, T);
    K = W.K;
    assert(isequal(size(K), [m, size(Aa,1)]), "closedLoopAnalysis:size", ...
           "%s: K is %dx%d but the augmented model has %d states.", kind, size(K), size(Aa,1));
    PHIcl = PHI - GAM*K;

    [V, Z] = eig(PHIcl);
    z = diag(Z);

    % Must agree with lqrdjv's closed-loop eigenvalues
    mis = max(arrayfun(@(zi) min(abs(zi - W.E)), z));
    if mis > 1e-6
        warning("closedLoopAnalysis:mismatch", ...
                "%s: eig(PHI - GAM*K) differs from lqrdjv E by %.2e.", kind, mis);
    end

    % Slowest first (largest |z|), conjugates kept adjacent
    [~, ord] = sortrows([-abs(z), -imag(z)]);
    z = z(ord);  V = V(:, ord);

    s    = log(z) / T;
    wn   = abs(s);
    zeta = -real(s) ./ wn;
    tau  = -1 ./ real(s);

    Vinv = inv(V);
    P = abs(V .* Vinv.');                 % p_ki = |V(k,i) * Vinv(i,k)|
    P = P ./ sum(P, 1);
    [~, dom] = max(P, [], 1);

    R = struct("kind", kind, "T", T, "n", size(Aa,1), ...
        "PHI", PHI, "GAM", GAM, "PHIcl", PHIcl, "K", K, ...
        "z", z, "s", s, "wn", wn, "zeta", zeta, "tau", tau, ...
        "V", V, "P", P, "dom", dom(:), ...
        "stateTex", stateTex(:), "inputTex", inputTex(:), ...
        "blocks", blocks(:), "inBlock", inBlock, ...
        "weights", table(wMat, wVar, wVal, VariableNames=["Matrix","Variable","Value"]), ...
        "maxAbsZ", max(abs(z)), "stable", all(abs(z) < 1));

    if ~opts.Verbose, return; end

    fprintf("\n=== Closed loop: %s  (%d states, T = %g s) ===\n", kind, R.n, T);
    fprintf("  max |z| = %.6f   ->  %s\n", R.maxAbsZ, ...
            string(ifelse(R.stable, "stable (all |z| < 1)", "UNSTABLE")));
    fprintf("  eig(PHI - GAM*K) vs lqrdjv E: max difference %.2e\n", mis);
end

function [wMat, wVar, wVal] = addW(wMat, wVar, wVal, M, names, vals)
    wMat = [wMat; repmat(string(M), numel(vals), 1)];
    wVar = [wVar; names(:)];
    wVal = [wVal; vals(:)];
end

function out = ifelse(c, a, b)
    if c, out = a; else, out = b; end
end
