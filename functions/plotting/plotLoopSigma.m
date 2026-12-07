function fig = plotLoopSigma(w, sv, spec, titleStr, opts)
%PLOTLOOPSIGMA MIMO Bode magnitude (singular values of the loop gain) with
%the low- and high-frequency keep-out zones of the robustness specification.
%
%   fig = plotLoopSigma(w, sv, spec, titleStr)
%   fig = plotLoopSigma(w, sv, spec, titleStr, Nyquist=pi/T, FigNum=40, Markers=mk)
%
% Inputs:
%   w        - (N x 1) frequency [rad/s]
%   sv       - (N x m) singular values of L(e^{jwT}), largest first (absolute, not dB);
%              only the largest and smallest are plotted
%   spec     - struct with the frequency-domain specification:
%                .wd      [rad/s] upper end of the low-frequency band
%                .Kmin_dB [dB]    required sigma_min(L) for w <= wd
%                .wcMin   [rad/s] minimum crossover of sigma_min (0 dB floor up to wcMin)
%                .wcMax   [rad/s] maximum crossover of sigma_max
%                .m       function handle, multiplicative uncertainty bound m(w) (absolute)
%   titleStr - figure title (LaTeX)
%
% Name-value options:
%   Nyquist  - [rad/s] Nyquist frequency, drawn as a dashed line (default: none)
%   FigNum   - figure number (default 40)
%   Markers  - struct array with fields w, dB, label: extra points to mark on
%              the plot (default: none)
%
% The low-frequency keep-out zone lies below Kmin_dB for w <= wd and below
% 0 dB for wd < w <= wcMin: sigma_min(L) must stay above it. The
% high-frequency keep-out zone lies above min(0 dB, 1/m(w)) for w >= wcMax:
% sigma_max(L) must stay below it.
%
% See also: RUN_06_ROBUSTNESS

    arguments
        w        (:,1) double
        sv       double
        spec     (1,1) struct
        titleStr (1,1) string
        opts.Nyquist (1,1) double = NaN
        opts.FigNum  (1,1) double = 40
        opts.Markers struct = struct('w', {}, 'dB', {}, 'label', {})
    end

    db  = 20*log10(sv);
    yLo = min(-80, 10*floor(min(db(:))/10));
    yHi = max( 80, 10*ceil(max(db(:))/10));
    wLo = w(1);  wHi = w(end);

    fig = figure(opts.FigNum); clf;
    fig.Color = "w";  fig.Position(3:4) = [760 520];
    ax = axes(fig);  hold(ax, "on");  grid(ax, "on");  box(ax, "on");
    set(ax, "XScale", "log", "TickLabelInterpreter", "latex", "Layer", "top");
    ax.XMinorGrid = "on";  ax.Toolbar.Visible = "off";
    keep = [0.80 0.15 0.15];

    % ---- keep-out zones ---------------------------------------------------
    xl = [wLo, spec.wd, spec.wd, spec.wcMin, spec.wcMin, wLo];
    yl = [spec.Kmin_dB, spec.Kmin_dB, 0, 0, yLo, yLo];
    hK = patch(ax, xl, yl, keep, "FaceAlpha", 0.15, "EdgeColor", keep, "LineWidth", 1);
    wh = logspace(log10(spec.wcMax), log10(wHi), 200).';
    bh = min(0, -20*log10(spec.m(wh)));
    patch(ax, [wh; flipud(wh)], [bh; yHi*ones(size(wh))], keep, ...
          "FaceAlpha", 0.15, "EdgeColor", keep, "LineWidth", 1);

    % ---- singular values ----------------------------------------------------
    yline(ax, 0, "-", "Color", [0.3 0.3 0.3], "HandleVisibility", "off");
    m = size(db, 2);                    % only the bounds sigma_max and sigma_min are drawn
    h = [plot(ax, w, db(:,1), "-",  "Color", [0.00 0.30 0.60], "LineWidth", 2), ...
         plot(ax, w, db(:,m), "--", "Color", [0.85 0.40 0.00], "LineWidth", 2)];
    lab = ["$\bar\sigma(L)$", "$\underline\sigma(L)$"];

    % crossover of the largest singular value
    i0 = find(db(:,1) < 0, 1);
    if ~isempty(i0) && i0 > 1
        wc = interp1(db(i0-1:i0,1), w(i0-1:i0), 0);
        plot(ax, wc, 0, "s", "MarkerSize", 8, "MarkerFaceColor", [0.00 0.30 0.60], ...
             "MarkerEdgeColor", "w", "HandleVisibility", "off");
        text(ax, wc, 4, sprintf("$\\omega_c = %.3g$ rad/s", wc), "Interpreter", "latex", ...
             "HorizontalAlignment", "right", "VerticalAlignment", "bottom");
    end

    for k = 1:numel(opts.Markers)
        mk = opts.Markers(k);
        plot(ax, mk.w, mk.dB, "d", "MarkerSize", 8, "MarkerFaceColor", "k", ...
             "MarkerEdgeColor", "w", "HandleVisibility", "off");
        text(ax, mk.w, mk.dB, "  " + string(mk.label), "Interpreter", "latex", ...
             "VerticalAlignment", "middle");
    end

    if ~isnan(opts.Nyquist)
        xline(ax, opts.Nyquist, "--", "Nyquist", "Color", [0.3 0.3 0.3], ...
              "Interpreter", "latex", "LabelVerticalAlignment", "bottom", "HandleVisibility", "off");
    end

    xlim(ax, [wLo wHi]);  ylim(ax, [yLo yHi]);
    xlabel(ax, "Frequency [rad/s]", "Interpreter", "latex");
    ylabel(ax, "Singular values of $L(e^{j\omega T})$ [dB]", "Interpreter", "latex");
    title(ax, titleStr, "Interpreter", "latex");
    legend(ax, [h, hK], [lab, "keep-out zone"], "Interpreter", "latex", "Location", "northeast");
end
