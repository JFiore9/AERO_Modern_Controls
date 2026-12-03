function printModes(modes, titleStr, tau_act)
    fprintf('\n===== %s (actuator tau = %g s) =====\n', titleStr, tau_act);
    fprintf('%24s %12s %10s %12s\n', 'Eigenvalue', 'wn [rad/s]', 'zeta', 'tau [s]');
    for i = 1:height(modes)
        l = modes.lambda(i);
        fprintf('%11.4f %+11.4fj %12.4f %10.4f %12.4f\n', ...
            real(l), imag(l), modes.wn_rad_s(i), modes.zeta(i), modes.tau_s(i));
    end

    % Flag any eigenvalue with a positive real part (unstable closed loop)
    unstable = real(modes.lambda) > 1e-9;
    if any(unstable)
        warning('printModes:unstable', ...
            '%s: %d eigenvalue(s) with positive real part (max Re = %.4f 1/s). Closed loop is UNSTABLE.', ...
            titleStr, nnz(unstable), max(real(modes.lambda)));
    end
end
