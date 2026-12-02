function modes = polesToModes(lam)
% Frequency, damping, and time constant for any set of s-plane eigenvalues.
    tol = 1e-9;
    [~, idx] = sort(real(lam), 'descend');   % slowest modes first
    lam = lam(idx);
    n = numel(lam);
    wn = abs(lam);  zeta = zeros(n,1);  tau = zeros(n,1);
    for i = 1:n
        if wn(i) < tol                       % pure integrator
            zeta(i) = NaN;  tau(i) = Inf;
        else
            zeta(i) = -real(lam(i)) / wn(i);
            tau(i)  = -1 / real(lam(i));
        end
    end
    modes = table(lam, wn, zeta, tau, ...
        'VariableNames', {'lambda','wn_rad_s','zeta','tau_s'});
end
