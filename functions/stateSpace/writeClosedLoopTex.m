function files = writeClosedLoopTex(R, tag, outDir)
%WRITECLOSEDLOOPTEX Write the LaTeX tables for one closed-loop design.
%
% Syntax:
%   files = writeClosedLoopTex(R, tag, outDir)
%
% Inputs:
%   R      - struct from closedLoopAnalysis
%   tag    - file prefix, e.g. "NZSP"
%   outDir - output folder, e.g. results/closedLoop
%
% Writes (each is only the body; \input it inside a table or the text):
%   <tag>_state.tex    gather* display defining the state and input vectors
%   <tag>_modes.tex    tabular: mode, z, |z|, s, wn, zeta, tau, dominant state
%   <tag>_eigvec.tex   tabular: states x modes, each column scaled to max 1
%   <tag>_weights.tex  tabular: matrix, weighted variable, value
%   <tag>_gains.tex    tabular: K transposed, states x inputs
%
% Numbers use siunitx \num{}. Complex-conjugate pairs share one row/column
% (only the +j member is listed). Wide tables are wrapped in \resizebox.

    if ~isfolder(outDir), mkdir(outDir); end
    files = strings(0,1);

    % Modes to list: drop the -j member of each conjugate pair
    tolI = 1e-9;
    keep = find(imag(R.z) >= -tolI);
    nk   = numel(keep);

    % ---- State and input vectors ------------------------------------------
    f = fullfile(outDir, tag + "_state.tex");
    L = strings(0,1);
    L(end+1) = "\begin{gather*}";
    L(end+1) = "\bm{x} = \left[\," + strjoin(R.blocks.' + "^T", ",\ ") + "\,\right]^T \in \mathbb{R}^{" + R.n + "}," + ...
               " \qquad \bm{u} = " + R.inBlock + " \in \mathbb{R}^{" + numel(R.inputTex) + "} \\";
    defs = strings(1, numel(R.blocks) + 1);
    for b = 1:numel(R.blocks)
        defs(b) = R.blocks(b) + " = \left[\," + strjoin(R.stateTex(3*b-2:3*b).', ",\ ") + "\,\right]^T";
    end
    defs(end) = R.inBlock + " = \left[\," + strjoin(R.inputTex.', ",\ ") + "\,\right]^T";
    for b = 1:2:numel(defs)                          % two definitions per line
        seg = strjoin(defs(b:min(b+1, numel(defs))), ", \qquad ");
        if b + 1 < numel(defs), seg = seg + " \\"; end
        L(end+1) = seg;
    end
    L(end+1) = "\end{gather*}";
    files(end+1) = writeLines(f, L);

    % ---- Modes ------------------------------------------------------------
    f = fullfile(outDir, tag + "_modes.tex");
    L = strings(0,1);
    L(end+1) = "\begin{tabular}{rrrrrrrl}";
    L(end+1) = "\toprule";
    L(end+1) = "Mode & $z$ & $|z|$ & $s = \ln z / T$ [\si{\per\second}] & $\omega_n$ [\si{\radian\per\second}] & $\zeta$ & $\tau$ [\si{\second}] & Dominant state \\";
    L(end+1) = "\midrule";
    for c = 1:nk
        i  = keep(c);
        zi = R.z(i);  si = R.s(i);
        isPair = abs(imag(zi)) > tolI;
        negReal = ~isPair && real(zi) < 0;
        if isPair
            zStr = "$" + num(real(zi), "%.6f") + " \pm " + num(imag(zi), "%.6f") + "j$";
        else
            zStr = "$" + num(real(zi), "%.6f") + "$";
        end
        if isPair || negReal
            sStr = "$" + num(real(si), "%.4g") + " \pm " + num(abs(imag(si)), "%.4g") + "j$";
            if negReal, sStr = sStr + "$^\dagger$"; end
        else
            sStr = "$" + num(real(si), "%.4g") + "$";
        end
        if negReal
            zetaStr = "--";
        else
            zetaStr = num(R.zeta(i), "%.3f");
        end
        L(end+1) = c + " & " + zStr + " & " + num(abs(zi), "%.6f") + " & " + sStr + ...
                   " & " + num(R.wn(i), "%.4g") + " & " + zetaStr + " & " + ...
                   num(R.tau(i), "%.4g") + " & $" + R.stateTex(R.dom(i)) + "$ \\";
    end
    L(end+1) = "\bottomrule";
    L(end+1) = "\end{tabular}";
    files(end+1) = writeLines(f, wrapWide(L, 8));

    % ---- Eigenvectors -----------------------------------------------------
    f = fullfile(outDir, tag + "_eigvec.tex");
    Vk = R.V(:, keep);
    for c = 1:nk
        [~, im] = max(abs(Vk(:,c)));
        Vk(:,c) = Vk(:,c) / Vk(im,c);                 % largest entry -> 1
    end
    L = strings(0,1);
    L(end+1) = "\begin{tabular}{l" + strjoin(repmat("r", 1, nk), "") + "}";
    L(end+1) = "\toprule";
    L(end+1) = "State & " + strjoin(string(1:nk), " & ") + " \\";
    L(end+1) = "\midrule";
    for r = 1:R.n
        row = strings(1, nk);
        for c = 1:nk, row(c) = cplx(Vk(r,c)); end
        L(end+1) = "$" + R.stateTex(r) + "$ & " + strjoin(row, " & ") + " \\";
    end
    L(end+1) = "\bottomrule";
    L(end+1) = "\end{tabular}";
    files(end+1) = writeLines(f, wrapWide(L, nk + 1));

    % ---- Weights ----------------------------------------------------------
    f = fullfile(outDir, tag + "_weights.tex");
    Wt = R.weights;
    L = strings(0,1);
    L(end+1) = "\begin{tabular}{llr}";
    L(end+1) = "\toprule";
    L(end+1) = "Matrix & Weighted variable & Diagonal entry \\";
    L(end+1) = "\midrule";
    prev = "";
    for k = 1:height(Wt)
        M = Wt.Matrix(k);
        if M ~= prev && k > 1, L(end+1) = "\midrule"; end
        if M ~= prev, mStr = "$\bm{" + M + "}$"; else, mStr = ""; end
        L(end+1) = mStr + " & $" + Wt.Variable(k) + "$ & " + num(Wt.Value(k), "%.6g") + " \\";
        prev = M;
    end
    L(end+1) = "\bottomrule";
    L(end+1) = "\end{tabular}";
    files(end+1) = writeLines(f, L);

    % ---- Gains (K transposed: one row per state) ---------------------------
    f = fullfile(outDir, tag + "_gains.tex");
    L = strings(0,1);
    L(end+1) = "\begin{tabular}{l" + strjoin(repmat("r", 1, size(R.K,1)), "") + "}";
    L(end+1) = "\toprule";
    L(end+1) = "State & " + strjoin("$" + R.inputTex.' + "$", " & ") + " \\";
    L(end+1) = "\midrule";
    for r = 1:R.n
        L(end+1) = "$" + R.stateTex(r) + "$ & " + ...
                   strjoin(arrayfun(@(v) num(v, "%.5g"), R.K(:, r).'), " & ") + " \\";
    end
    L(end+1) = "\bottomrule";
    L(end+1) = "\end{tabular}";
    files(end+1) = writeLines(f, L);
end

% -------------------------------------------------------------------------
function s = num(v, fmt)
% siunitx number; sprintf exponents like 1.2e+05 are parsed by \num.
    if ~isfinite(v)
        if isinf(v), s = "$\infty$"; else, s = "--"; end
        return
    end
    s = "\num{" + string(sprintf(fmt, v)) + "}";
end

function s = cplx(c)
% One eigenvector entry: 0, a real number, or a +/- bj.
    if abs(c) < 1e-3, s = "$0$"; return, end
    if abs(imag(c)) < 1e-3
        s = "$" + num(real(c), "%.3g") + "$";
    else
        sg = " + "; if imag(c) < 0, sg = " - "; end
        s = "$" + num(real(c), "%.3g") + sg + num(abs(imag(c)), "%.3g") + "j$";
    end
end

function L = wrapWide(L, nCols)
% Shrink tables with many columns to the text width.
    if nCols > 7
        L = ["\resizebox{\linewidth}{!}{%"; L(:); "}"];   % L grows as a row; make it a column
    end
end

function f = writeLines(f, L)
    fid = fopen(f, "w");
    assert(fid > 0, "writeClosedLoopTex:open", "Cannot open %s for writing.", f);
    fprintf(fid, "%s\n", L);
    fclose(fid);
end
