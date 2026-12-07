%% run_07_mismodeledRobustness
% Where the mismodeled (2 kg payload) plant falls relative to the robustness
% bounds of run_06. The nominal loop L(z) and the loop on the true plant
% Lt(z), both with the nominal gain K and broken at the torque command, give
% the actual multiplicative input error seen by the loop,
%
%   Lt = L (I + Delta)   ->   Delta(z) = L^-1 Lt - I,
%
% which is compared with the assumed bound m(w) and with what the loop can
% tolerate, 1/sigma_max(T), T = L (I+L)^-1. sigma_max(T)*sigma_max(Delta) < 1
% at all w is sufficient for stability on the true plant (both plants have
% one unstable pole); it is not necessary, so the true closed-loop poles are
% also checked.
%
% Gains come from the nominal controller files. The true plant comes from
% joint_PI_SDR_3DOF_misModeledMass.m (there is no SDR mismodeled file).
% Writes results/robustness/<tag>_mismodeled_delta.svg / .pdf.

clear; clc; close all;
repo = fileparts(fileparts(mfilename("fullpath")));    % scripts -> repo
addpath(repo);
startup_class;

m = @(w) min(abs(1i*w + 15)/150, 3.5);                 % same bound as run_06

Wm  = runAndCollect(fullfile(repo, "Joint Space Controllers", "joint_PI_SDR_3DOF_misModeledMass.m"));
Atr = Wm.A_true_aug;  Btr = Wm.B_true_aug;

%          file                  kind       tag                label
loops = ["joint_SDR_3DOF",     "SDR",     "joint_SDR",       "SDR";
         "joint_PI_SDR_3DOF",  "PI_SDR",  "joint_PI_SDR",    "PI-SDR"];

for k = 1:size(loops,1)
    [file, kind, tag, label] = deal(loops(k,1), loops(k,2), loops(k,3), loops(k,4));
    W = runAndCollect(fullfile(repo, "Joint Space Controllers", file + ".m"));
    close all
    K = W.K;  T = W.T_s;
    [Aa, Ba, At, Bt] = deal(W.A_aug, W.B_aug, Atr, Btr);
    if kind == "PI_SDR"                                 % integrator states driven by H x
        p  = size(W.H,1);  n = size(Aa,1);  mu = size(Ba,2);
        Aa = [Aa, zeros(n,p); W.H, zeros(p)];   Ba = [Ba; zeros(p,mu)];
        At = [At, zeros(n,p); W.H, zeros(p)];   Bt = [Bt; zeros(p,mu)];
    end
    [PHI,  GAM ] = c2d(Aa, Ba, T);
    [PHIt, GAMt] = c2d(At, Bt, T);
    N = size(PHI,1);  I3 = eye(size(K,1));

    w = logspace(-3, log10(pi/T), 2000).';
    sD = zeros(size(w));  sT = zeros(size(w));
    for i = 1:numel(w)
        z  = exp(1j*w(i)*T);
        L  = K * ((z*eye(N) - PHI ) \ GAM );
        Lt = K * ((z*eye(N) - PHIt) \ GAMt);
        sD(i) = max(svd(L \ Lt - I3));                  % actual Delta
        sT(i) = max(svd(L / (I3 + L)));                 % sigma_max(T)
    end
    [pk, iw] = max(sD .* sT);
    zTrue = max(abs(eig(PHIt - GAMt*K)));
    fprintf("%s: max sigma(T)*sigma(Delta) = %.2f at %.1f rad/s (< 1 sufficient); ", label, pk, w(iw));
    fprintf("true closed loop max|z| = %.5f (%s)\n", zTrue, string(ifelse(zTrue < 1, "stable", "UNSTABLE")));

    fig = figure(40 + k);  clf;  hold on;  grid on;  box on;
    fill([w; flipud(w)], 20*log10([max(sD, m(w)); flipud(m(w))]), [0.75 0.22 0.17], ...
         FaceAlpha=0.15, EdgeColor="none", HandleVisibility="off");
    semilogx(w, 20*log10(m(w)), "k--", LineWidth=1.5, DisplayName="assumed bound $m(\omega)$");
    semilogx(w, 20*log10(sD),   LineWidth=2, Color=[0.75 0.22 0.17], DisplayName="2 kg payload: $\bar\sigma(\Delta)$");
    semilogx(w, -20*log10(sT),  LineWidth=2, Color=[0.12 0.37 0.66], DisplayName="tolerable: $1/\bar\sigma(T)$");
    xline(pi/T, ":", "Nyquist", Color=[0.5 0.5 0.5], HandleVisibility="off");
    set(gca, XScale="log");  xlim([w(1) pi/T]);  ylim([-30 25]);
    xlabel("Frequency [rad/s]");  ylabel("Magnitude [dB]");
    title(sprintf("%s (joint space): payload model error vs.\\ robustness bounds, $T = %g$ s", label, T));
    legend(Location="southwest");
    saveFigSVG(fig, tag + "_mismodeled_delta", "robustness");
end

% -------------------------------------------------------------------------
function out = ifelse(c, a, b)
    if c, out = a; else, out = b; end
end

function W__ = runAndCollect(scriptPath__)
% Runs a controller script in this function's workspace and returns every
% variable it leaves behind as fields of a struct.
    run(scriptPath__);
    names__ = who;
    W__ = struct();
    for i__ = 1:numel(names__)
        W__.(names__{i__}) = eval(names__{i__});
    end
end
