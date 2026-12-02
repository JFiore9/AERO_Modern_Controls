function m = trackMetrics(t, s, s0, sf, band)
% Rise/settling/overshoot for a signal s stepping from s0 toward sf.
%   band (optional): absolute settling half-width, in the units of s.
%   Omitted or empty -> +/-2% of the step (original behavior).
%   An absolute band is needed in task space, where an axis with no
%   commanded step has no 2% band to settle into.
    if nargin < 5, band = []; end
    dS = sf - s0;
    m.ss_err = s(end) - sf;                      % at tf, units of s

    if isempty(band)
        if abs(dS) < eps
            m.TR = NaN; m.TS = NaN; m.overshoot_pct = NaN;
            return
        end
        out = abs(s - sf) > 0.02*abs(dS);        % outside +/-2% of the step
    else
        out = abs(s - sf) > band;                % outside +/-band
    end

    iS = find(out, 1, 'last');                   % last time outside the band
    if isempty(iS),        m.TS = 0;
    elseif iS == numel(t), m.TS = NaN;           % never settled in the sim window
    else,                  m.TS = t(iS+1);
    end

    if abs(dS) < eps                             % no step: rise/overshoot undefined
        m.TR = NaN; m.overshoot_pct = NaN;
        return
    end
    e = (s - s0) / dS;                           % normalized: 0 -> 1
    iR = find(e >= 0.90, 1, 'first');            % 90% of the step
    if isempty(iR), m.TR = NaN; else, m.TR = t(iR); end
    m.overshoot_pct = max(0, max(e) - 1) * 100;
end
