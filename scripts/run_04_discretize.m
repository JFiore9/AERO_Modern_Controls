%% run_04_discretize
% Checkpoint 2: select a sample period and discretize.
%
%   (a) Select T and justify the choice.
%   (b) Discretize and verify discrete controllability and observability.
%
% Prerequisite: run_03_stateSpace.

clear; clc; close all;
startup_class;

fprintf("\n=========================================================\n");
fprintf("  run_04_discretize\n");
fprintf("=========================================================\n");

ssFile = fullfile("results","stateSpace.mat");
assert(isfile(ssFile), "State-space model not found. Run run_03_stateSpace first.");
L = load(ssFile);

sys    = L.sys;        % nominal-pose model
sysAll = L.sysAll;     % all three poses
labels = L.labels;
poses  = L.poses;
nP     = numel(sysAll);

%% ------------------------------------------------------------------
%  (a) Sample-period selection
%  ------------------------------------------------------------------
fprintf("\n--- (a) Sample period selection ------------------------\n");

% Gather the spectrum across ALL poses: the controller must remain valid
% wherever the arm is operated, so the binding constraint comes from the
% fastest mode anywhere, not just at the nominal pose.
lamAll = [];
for k = 1:nP
    lamAll = [lamAll; eig(sysAll{k}.A)];                     %#ok<AGROW>
end

absLam   = abs(lamAll);
lamFast  = max(absLam);                       % fastest mode, any pose
tauFast  = 1/lamFast;
lamUnst  = max(real(lamAll));                 % most unstable pole
tDouble  = log(2)/lamUnst;

% Nominal pose alone, for comparison
lamNom     = eig(sys.A);
tauFastNom = 1/max(abs(lamNom));

fprintf("\n  Spectrum summary\n");
fprintf("    fastest |lambda|, any pose : %8.4f rad/s  (tau = %.2f ms)\n", ...
        lamFast, 1e3*tauFast);
fprintf("    fastest |lambda|, nominal  : %8.4f rad/s  (tau = %.2f ms)\n", ...
        1/tauFastNom, 1e3*tauFastNom);
fprintf("    most unstable pole         : %+8.4f 1/s   (doubling %.1f ms)\n", ...
        lamUnst, 1e3*tDouble);

% --- The four criteria ------------------------------------------------
T_nyquist = pi / lamFast;              % ws > 2*|lam|max
T_resolve = tauFast / 10;              % >= 10 samples per fastest tau
T_unstable= tDouble / 20;              % >= 20 samples per doubling time
T_hardware= 1e-3;                      % typical 1 kHz joint servo floor

critName = ["Nyquist floor"; "Resolve fastest mode"; ...
            "Track the instability"; "Hardware floor"];
critReq  = ["T < pi/|lam|max"; "T <= tau_min/10"; ...
            "T <= t_double/20"; "T >= 1/1000"];
critVal  = [T_nyquist; T_resolve; T_unstable; T_hardware];

fprintf("\n  Criteria\n");
disp(table(critName, critReq, 1e3*critVal, ...
     VariableNames=["criterion","requirement","T_limit_ms"]));

T_upper = min([T_nyquist, T_resolve, T_unstable]);
fprintf("  Binding upper limit : %.3f ms\n", 1e3*T_upper);
fprintf("  Hardware lower limit: %.3f ms\n", 1e3*T_hardware);

% --- Selection ---------------------------------------------------------
T = 2e-3;                               % 500 Hz
assert(T <= T_upper && T >= T_hardware, ...
    "Chosen T = %.4g s is outside the admissible band.", T);

fprintf("\n  SELECTED T = %.4g s  (%.0f Hz)\n", T, 1/T);
fprintf("    samples per fastest tau      : %.1f   (worst pose)\n", tauFast/T);
fprintf("    samples per doubling time    : %.1f\n", tDouble/T);
fprintf("    ws / |lambda|max, worst pose : %.1f\n", (2*pi/T)/lamFast);
fprintf("    (discretizeAndVerify reports this ratio for whichever single\n");
fprintf("     model it is given, so its value is larger at the nominal pose.)\n");

%% ------------------------------------------------------------------
%  (b) Discretize the nominal model and verify
%  ------------------------------------------------------------------
fprintf("\n--- (b) Discretization ---------------------------------\n");

R = discretizeAndVerify(sys, T, Verbose=true);

format short g
fprintf("Phi =\n");    disp(round(R.sysd.A, 6));
fprintf("Gamma =\n");  disp(round(R.sysd.B, 6));

%% ------------------------------------------------------------------
%  Repeat at the other two poses
%  ------------------------------------------------------------------
fprintf("\n--- Verification at all three poses --------------------\n");
Rall = cell(nP,1);
ok   = true(nP,1);
for k = 1:nP
    Rall{k} = discretizeAndVerify(sysAll{k}, T, Verbose=false);
    ok(k)   = Rall{k}.controllable && Rall{k}.observable;
    fprintf("  %-16s  ctrb %s  obsv %s  max|z| = %.6f  alias margin %s\n", ...
        labels(k), string(Rall{k}.controllable), string(Rall{k}.observable), ...
        Rall{k}.maxAbsZ, ...
        string(round(Rall{k}.aliasMargin,1)));
end
if all(ok)
    fprintf("\n  [PASS] discrete controllability and observability hold at all poses.\n");
else
    fprintf("\n  [FAIL] lost at pose(s) %s.\n", mat2str(find(~ok).'));
end

%% ------------------------------------------------------------------
%  Sensitivity: does any nearby T break it?
%  ------------------------------------------------------------------
fprintf("\n--- Sweep over T ---------------------------------------\n");
Tsweep = logspace(log10(5e-4), log10(0.2), 400);
ctrbOK = false(size(Tsweep));
maxZ   = zeros(size(Tsweep));
minSep = zeros(size(Tsweep));
for i = 1:numel(Tsweep)
    Ri = discretizeAndVerify(sys, Tsweep(i), Verbose=false);
    ctrbOK(i) = Ri.controllable && Ri.observable;
    maxZ(i)   = Ri.maxAbsZ;
    minSep(i) = Ri.minPairSep;
end
fprintf("  controllable+observable over the swept range: %.1f%% of samples\n", ...
        100*mean(ctrbOK));
if all(ctrbOK)
    fprintf("  No pathological sample period found between %.2g and %.2g s.\n", ...
            Tsweep(1), Tsweep(end));
end

%% ------------------------------------------------------------------
%  Figures
%  ------------------------------------------------------------------
fig = figure(Position=[100 100 1150 460], Color="w");
tiledlayout(1,2, TileSpacing="compact", Padding="compact");

nexttile; hold on; grid on; axis equal;
th = linspace(0,2*pi,400);
plot(cos(th), sin(th), "k--", DisplayName="unit circle");
mks = ["o","s","^"];
for k = 1:nP
    z = Rall{k}.lamD;
    plot(real(z), imag(z), mks(k), MarkerSize=9, LineWidth=1.4, ...
         DisplayName=labels(k));
end
xlabel("Re(z)"); ylabel("Im(z)");
title(sprintf("Discrete poles, T = %.4g s", T));
legend(Location="best");

nexttile; hold on; grid on;
semilogx(Tsweep, minSep, LineWidth=1.5);
set(gca, XScale="log", YScale="log");
xline(T, "r--", LineWidth=1.5);
xlabel("T  [s]"); ylabel("min separation of discrete eigenvalues");
title("Aliasing margin vs sample period");
legend(["min |z_i - z_j|", sprintf("selected T = %.4g s", T)], Location="best");

if ~isfolder("results"), mkdir("results"); end
exportgraphics(fig, fullfile("results","discretization.png"), Resolution=200);
fprintf("\nFigure written to results/discretization.png\n");

%% ------------------------------------------------------------------
save(fullfile("results","discrete.mat"), "R", "Rall", "T", "labels", "poses");
fprintf("Saved to results/discrete.mat\n\n");
