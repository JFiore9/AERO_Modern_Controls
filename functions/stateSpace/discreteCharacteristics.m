function [modes, V, fig] = discreteCharacteristics(PHI, T, opts)
%DISCRETECHARACTERISTICS Modal characteristics of a discrete system matrix
%and a unit-circle pole plot.
%
%   modes = discreteCharacteristics(PHI, T)
%   [modes, V, fig] = discreteCharacteristics(PHI, T, Name=Value)
%
%   Works for any discrete state-transition matrix:
%     open loop:    PHI
%     closed loop:  PHI - GAM*K   (or the augmented PI / CRW equivalent)
%
%   Inputs
%     PHI - (n x n) discrete state-transition matrix
%     T   - sample period [s]
%   Name-value options
%     Title      - figure title (default 'Discrete poles')
%     FigNum     - figure number (default 20)
%     StateNames - 1xn cellstr; adds the two dominant states of each mode
%     SaveName   - if given, saves results/<SubDir>/<SaveName>.svg via saveFigSVG
%     SubDir     - results subfolder for SaveName (default '')
%     Zoom       - [xmin xmax halfHeight] of the zoom panel near z = 1
%                  (default [0.955 1.02 0.03])
%     Print      - print the table to the command window (default true)
%
%   Outputs
%     modes - table, slowest (largest |z|) first: z, |z|, s = ln(z)/T,
%             wn [rad/s], zeta, tau [s], stability, dominant states
%     V     - eigenvectors of PHI, columns in the same order, each scaled
%             so its largest-magnitude entry is 1
%     fig   - figure handle
%
%   Real poles have no oscillation: zeta = 1 for a stable real pole,
%   zeta = -1 for an unstable one, NaN for a pole at z = 1 (integrator).

    arguments
        PHI (:,:) double
        T (1,1) double {mustBePositive}
        opts.Title (1,:) char = 'Discrete poles'
        opts.FigNum (1,1) double = 20
        opts.StateNames cell = {}
        opts.SaveName (1,:) char = ''
        opts.SubDir (1,:) char = ''
        opts.Zoom (1,3) double = [0.955 1.02 0.03]
        opts.Print (1,1) logical = true
    end

    tol = 1e-9;
    [V, Dg] = eig(PHI);
    z = diag(Dg);
    [~, idx] = sort(abs(z), 'descend');
    z = z(idx);  V = V(:, idx);
    n = numel(z);

    s    = log(z) / T;                     % equivalent s-plane eigenvalues
    absz = abs(z);
    wn   = abs(s);
    zeta = nan(n,1);  tau = inf(n,1);  stability = strings(n,1);  dominant = strings(n,1);
    for k = 1:n
        if wn(k) > tol
            zeta(k) = -real(s(k)) / wn(k);
            if abs(real(s(k))) > tol, tau(k) = -1 / real(s(k)); end
        end
        if absz(k) > 1 + tol,      stability(k) = "unstable";
        elseif absz(k) > 1 - tol,  stability(k) = "marginal";
        else,                      stability(k) = "stable";
        end
        [~, m] = max(abs(V(:,k)));  V(:,k) = V(:,k) / V(m,k);    % largest entry = 1
        if ~isempty(opts.StateNames)
            [vs, order] = sort(abs(V(:,k)), 'descend');
            keep = order(1:min(2, n));  keep = keep(vs(1:numel(keep)) > 0.1);
            dominant(k) = strjoin(string(opts.StateNames(keep)), ', ');
        end
    end

    modes = table(z, absz, s, wn, zeta, tau, stability, dominant, ...
        'VariableNames', {'z', 'abs_z', 's', 'wn_rad_s', 'zeta', 'tau_s', 'stability', 'dominant'});

    if opts.Print
        fprintf('\n===== %s (T = %g s) =====\n', opts.Title, T);
        fprintf('%22s %9s %22s %10s %8s %10s  %-9s %s\n', 'z', '|z|', 's = ln(z)/T', ...
                'wn', 'zeta', 'tau [s]', 'stability', 'dominant');
        for k = 1:n
            fprintf('%10.6f %+10.6fj %9.6f %10.4f %+10.4fj %10.4f %8.4f %10.4f  %-9s %s\n', ...
                real(z(k)), imag(z(k)), absz(k), real(s(k)), imag(s(k)), wn(k), zeta(k), ...
                tau(k), stability(k), dominant(k));
        end
    end

    % ---- unit-circle plot: full circle and zoom near z = 1 ----
    col.stable = [0.145 0.490 0.878];  col.marginal = [0.949 0.651 0];  col.unstable = [0.957 0.447 0.188];
    fig = figure(opts.FigNum); clf;
    th = linspace(0, 2*pi, 600);
    for p = 1:2
        ax = subplot(1, 2, p); hold(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal');
        plot(ax, cos(th), sin(th), 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2, 'HandleVisibility', 'off');
        xline(ax, 0, 'Color', [0.85 0.85 0.85], 'HandleVisibility', 'off');
        yline(ax, 0, 'Color', [0.85 0.85 0.85], 'HandleVisibility', 'off');
        for cat = ["stable", "marginal", "unstable"]
            sel = stability == cat;
            if any(sel)
                plot(ax, real(z(sel)), imag(z(sel)), 'x', 'MarkerSize', 10, 'LineWidth', 2, ...
                     'Color', col.(char(cat)), 'DisplayName', char(cat));
            end
        end
        xlabel(ax, 'Re($z$)', 'Interpreter', 'latex'); ylabel(ax, 'Im($z$)', 'Interpreter', 'latex');
    end
    ax1 = subplot(1, 2, 1);
    xlim(ax1, [-1.15 1.15]); ylim(ax1, [-1.15 1.15]);
    zm = opts.Zoom;
    rectangle(ax1, 'Position', [zm(1), -zm(3), zm(2) - zm(1), 2*zm(3)], 'LineStyle', '--', ...
              'EdgeColor', [0.4 0.4 0.4]);
    title(ax1, 'Unit circle', 'Interpreter', 'latex');
    

    ax2 = subplot(1, 2, 2);
    xlim(ax2, zm(1:2)); ylim(ax2, [-zm(3) zm(3)]);
    title(ax2, 'Zoom near $z = 1$', 'Interpreter', 'latex');
    legend(ax2, 'Location', 'northwest', 'Interpreter', 'latex');
    inZoom = find(real(z) > zm(1) & real(z) < zm(2) & abs(imag(z)) < zm(3));
    [~, o] = sort(real(z(inZoom)));  inZoom = inZoom(o);
    for i = 1:numel(inZoom)                                   % alternate labels above / below
        k = inZoom(i);  dy = (2*mod(i, 2) - 1) * 0.25 * zm(3);
        text(ax2, real(z(k)), imag(z(k)) + dy, sprintf('%.4f', real(z(k))), ...
             'HorizontalAlignment', 'center', 'FontSize', 8);
    end
    sgtitle(sprintf('%s, $T = %g$ s', opts.Title, T), 'Interpreter', 'latex');

    if ~isempty(opts.SaveName)
        saveFigSVG(fig, opts.SaveName, opts.SubDir);
    end
end
