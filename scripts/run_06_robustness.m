%% run_06_robustness
% Frequency-domain robustness of the LQ designs (Block 8): singular values
% of the loop gain broken at the plant input,
%
%   L(z) = K (zI - PHI)^-1 GAM,      z = e^{j w T},  0 < w <= pi/T,
%
% checked against the low- and high-frequency specification below. For
% each loop this script writes to results/robustness:
%   <tag>_sigma.svg / .pdf   MIMO Bode magnitude plot with keep-out zones
%   robustness_summary.tex   crossover, bounds and guaranteed margins
%
% The loop is broken at the plant input, the torque command tau_c, for every
% design. For the PI-CRW-NZSP, whose LQ input is the torque rate, the
% integrator that forms tau_c is moved to the controller side so that its
% loop is cut at the same physical point as the others (see crwLoop below).
%
% Only the feedback loop matters here: the NZSP command term N*y* lies
% outside the loop, so L does not depend on the command (step or sinusoid),
% and the SDR and NZSP loops are the same in joint and task space (their K
% depends on Q and R only). PHI, GAM and K come from closedLoopAnalysis,
% exactly as in run_05_closedLoop.
%
% Paths are found from this file's location, so it runs from any folder.

clear; clc; close all;
repo = fileparts(fileparts(mfilename("fullpath")));    % scripts -> repo
addpath(repo);
startup_class;

% ---- Frequency-domain specification (derived for the arm; Block 8 procedure) --
% Low frequency
spec.wd       = 0.5;                     % [rad/s] motion band: commands and disturbances below wd
spec.Kmin_dB  = 20;                      % [dB] errors attenuated by 0.1 in the band: sigma_min(L) >= 20 dB
spec.slopeMax = -20;                     % [dB/dec] zero steady-state error: sigma_min slope at least -20 dB/dec as w -> 0
% Crossover
spec.wcMin    = 1.5;                     % [rad/s] sigma_min(L) crossover >= 1.5 rad/s (settling time <= 4 s)
spec.wcMax    = 50;                      % [rad/s] sigma_max(L) crossover <= 50 rad/s (below the unmodeled dynamics)
% High frequency: actuator time constant 2-10 ms (5 ms modeled) plus a one-sample
% computation delay, bounded by m(w) = |(jw+15)/150|, which saturates at 3.5
spec.m        = @(w) min(abs(1i*w + 15)/150, 3.5);
% Guaranteed multiloop margins
spec.alphaMin = 0.5;                     % min sigma(I+L) >= 0.5: GM [-3.5, +6.0] dB, PM +/-29 deg

% ---- Loops to analyze -------------------------------------------------------
% Joint-space controllers on the correctly modeled plant. The specification
% applies to the SDR and PI-SDR; the NZSP designs are shown for comparison.
%          folder                     file                       kind            tag                    label
loops = ["Joint Space Controllers",  "joint_SDR_3DOF",          "SDR",          "joint_SDR",           "SDR";
         "Joint Space Controllers",  "joint_PI_SDR_3DOF",       "PI_SDR",       "joint_PI_SDR",        "PI-SDR";
         "Joint Space Controllers",  "joint_NZSP_3DOF",         "NZSP",         "joint_NZSP",          "NZSP";
         "Joint Space Controllers",  "joint_PI_NZSP_3DOF",      "PI_NZSP",      "joint_PI_NZSP",       "PI-NZSP";
         "Joint Space Controllers",  "joint_PI_CRW_NZSP_3DOF",  "PI_CRW_NZSP",  "joint_PI_CRW_NZSP",   "PI-CRW-NZSP"];

outDir = fullfile(repo, "results", "robustness");
if ~isfolder(outDir), mkdir(outDir); end

rows = struct([]);
for k = 1:size(loops,1)
    [folder, file, kind, tag, label] = deal(loops(k,1), loops(k,2), loops(k,3), loops(k,4), loops(k,5));
    fprintf("\n--- %s ------------------------------------------\n", file);

    W = runAndCollect(fullfile(repo, folder, file + ".m"));
    close all
    R = closedLoopAnalysis(W, kind, Verbose=false);
    T = R.T;
    w = logspace(-3, log10(pi/T), 2000).';

    % Loop gain at the plant input and the return difference I + L
    Lfun = loopGain(W, R, kind);
    m  = size(W.B_aug, 2);
    sv = zeros(numel(w), m);  svRD = zeros(numel(w), 1);  svT = zeros(numel(w), 1);
    for i = 1:numel(w)
        L = Lfun(exp(1j*w(i)*T));
        sv(i,:)  = svd(L).';
        svRD(i)  = min(svd(eye(m) + L));                 % sigma_min(I + L)
        svT(i)   = max(svd(L / (eye(m) + L)));           % sigma_max(T), T = L (I+L)^-1
    end

    r = checkSpec(w, sv, svRD, svT, spec);
    r.label = label;  r.file = file;
    if k == 1, rows = r; else, rows(end+1) = r; end %#ok<AGROW>

    fig = plotLoopSigma(w, sv, spec, sprintf("%s (joint space): loop gain at the plant input, $T = %g$ s", label, T), ...
                        Nyquist=pi/T);
    saveFigSVG(fig, tag + "_sigma", "robustness");
    printCheck(r);
end

writeSummaryTex(rows, spec, fullfile(outDir, "robustness_summary.tex"));
fprintf("\nOutputs in %s\n\n", outDir);

% =============================================================================
function Lf = loopGain(W, R, kind)
% L(z) broken at the torque command tau_c.
    if kind ~= "PI_CRW_NZSP"
        % u = tau_c is the LQ input; the integrator states of the PI designs
        % are driven by H*x, so L = K (zI - PHI)^-1 GAM on the augmented model
        n  = size(R.PHI, 1);
        Lf = @(z) R.K * ((z*eye(n) - R.PHI) \ R.GAM);
    else
        Lf = crwLoop(W);
    end
end

function Lf = crwLoop(W)
% PI-CRW-NZSP cut at tau_c (not at its LQ input, the rate tau_c_dot).
% Opened at tau_c, the plant is driven by the cut signal v, while the
% controller keeps its own integrator tau_c (driven by the rate command
% u1 = -K1 x - K2 tau_c - K3 xi) and the error integrator xi:
%   xdot   = A x + B v
%   tcdot  = u1                    (controller integrator)
%   xidot  = H x + D v
% With v and u1 held over T, closing u1 = -K z and reading tau_c back gives
% tau_c,out = -L(z) v, so L(z) = -C (zI - (PHIo - GAMu K))^-1 GAMv.
    A = W.A_aug;  B = W.B_aug;  H = W.H;  D = W.D;
    n = size(A,1);  m = size(B,2);  p = size(H,1);
    Ao = [A,           zeros(n,m),  zeros(n,p);
          zeros(m,n),  zeros(m,m),  zeros(m,p);
          H,           zeros(p,m),  zeros(p,p)];
    Bv = [B; zeros(m,m); D];
    Bu = [zeros(n,m); eye(m); zeros(p,m)];
    [PHIo, GAMo] = c2d(Ao, [Bv, Bu], W.T_s);
    GAMv = GAMo(:, 1:m);  GAMu = GAMo(:, m+1:end);
    Acl = PHIo - GAMu*W.K;
    C   = [zeros(m,n), eye(m), zeros(m,p)];
    N   = size(Acl,1);
    Lf  = @(z) -C * ((z*eye(N) - Acl) \ GAMv);
end

function r = checkSpec(w, sv, svRD, svT, spec)
% Evaluate the specification on one loop.
    db = 20*log10(sv);
    smax = db(:,1);  smin = db(:,end);

    r.wcMax = crossing(w, smax);                 % crossover of sigma_max (0 dB)
    r.wcMin = crossing(w, smin);                 % crossover of sigma_min

    % Low frequency: attenuation floor in the band, and integral action
    r.sminAtWd = interp1(log10(w), smin, log10(spec.wd));
    r.attenOK  = all(smin(w <= spec.wd) >= spec.Kmin_dB);
    i1 = find(w >= 1e-3, 1);  i2 = find(w >= 1e-2, 1);
    r.lowSlope = (smin(i2) - smin(i1)) / log10(w(i2)/w(i1));   % [dB/dec]
    r.slopeOK  = r.lowSlope <= spec.slopeMax + 1;               % 1 dB/dec tolerance
    r.lowOK    = r.attenOK && r.slopeOK;

    % Crossover window: slowest direction fast enough, fastest not too fast
    r.crossOK = r.wcMin >= spec.wcMin && r.wcMax <= spec.wcMax;

    % High frequency: plot bound and the exact robust-stability test
    hi = w >= spec.wcMax;
    ub = min(0, -20*log10(spec.m(w(hi))));
    r.stabMargin = max(svT .* spec.m(w));        % < 1 required: sigma_max(T) < 1/m
    r.highOK = all(smax(hi) <= ub) && r.stabMargin < 1;

    % Guaranteed multiloop margins
    r.alpha = min(svRD);
    r.GM = 20*log10([1/(1 + r.alpha), 1/max(1 - r.alpha, eps)]);
    r.PM = rad2deg(2*asin(min(r.alpha, 2)/2));
    r.marginOK = r.alpha >= spec.alphaMin;
end

function wc = crossing(w, dB)
    i = find(dB < 0, 1);
    if isempty(i),  wc = Inf;  elseif i == 1,  wc = w(1);
    else,           wc = 10^interp1(dB(i-1:i), log10(w(i-1:i)), 0);
    end
end

function printCheck(r)
    yn = ["FAIL", "ok"];
    fprintf("  low frequency: sigma_min at wd = %.1f dB, slope %.0f dB/dec   [%s]\n", r.sminAtWd, r.lowSlope, yn(r.lowOK+1));
    fprintf("  crossover: sigma_min %.3g rad/s, sigma_max %.3g rad/s   [%s]\n", r.wcMin, r.wcMax, yn(r.crossOK+1));
    fprintf("  high frequency: max sigma_max(T)*m = %.2f (< 1 required)   [%s]\n", r.stabMargin, yn(r.highOK+1));
    fprintf("  margins: alpha = %.3f, GM [%.1f, %+.1f] dB, PM +/-%.1f deg   [%s]\n", r.alpha, r.GM, r.PM, yn(r.marginOK+1));
end

function writeSummaryTex(rows, spec, file)
% One row per loop: low frequency, crossover, high frequency, margins.
    yn = ["no", "yes"];
    L = "\begin{tabular}{lcccccccc}";
    L(end+1) = "\toprule";
    L(end+1) = "Loop & $\underline\sigma(L)$ at " + spec.wd + " rad/s [dB] & Slope [dB/dec] & Low freq. & " + ...
               "$\omega_c$ of $\underline\sigma$ / $\bar\sigma$ [rad/s] & Crossover & " + ...
               "$\max_\omega \bar\sigma(T)\,m$ & High freq. & $\alpha$, GM, PM \\";
    L(end+1) = "\midrule";
    for r = rows
        if r.GM(2) > 99, gmHi = "\infty"; else, gmHi = sprintf("%+.1f", r.GM(2)); end
        L(end+1) = sprintf("%s & %.1f & %.0f & %s & %.3g / %.3g & %s & %.2f & %s & %.2f, $[%.1f,\\ %s]$ dB, $\\pm%.0f^\\circ$ \\\\", ...
                           r.label, r.sminAtWd, r.lowSlope, yn(r.lowOK+1), r.wcMin, r.wcMax, yn(r.crossOK+1), ...
                           r.stabMargin, yn(r.highOK+1), r.alpha, r.GM(1), gmHi, r.PM); %#ok<AGROW>
    end
    L(end+1) = "\bottomrule";
    L(end+1) = "\end{tabular}";
    writelines(L, file);
end

function W__ = runAndCollect(scriptPath__)
% Runs a controller script in this function's workspace (the script starts
% with "clear", which only clears this workspace) and returns every
% variable it leaves behind as fields of a struct.
    run(scriptPath__);
    names__ = who;
    W__ = struct();
    for i__ = 1:numel(names__)
        W__.(names__{i__}) = eval(names__{i__});
    end
end
