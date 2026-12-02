function printModes(modes, titleStr, tau_act)
    fprintf('\n===== %s (actuator tau = %.2f s) =====\n', titleStr, tau_act);
    fprintf('%24s %12s %10s %12s\n', 'Eigenvalue', 'wn [rad/s]', 'zeta', 'tau [s]');
    for i = 1:height(modes)
        l = modes.lambda(i);
        fprintf('%11.4f %+11.4fj %12.4f %10.4f %12.4f\n', ...
            real(l), imag(l), modes.wn_rad_s(i), modes.zeta(i), modes.tau_s(i));
    end
end
