function [xc, yc, status, info] = supervisor(roi, p)
% SUPERVISOR  SNR-aware choice of centroiding method for one star (Option A).
%
%   [xc, yc, status]       = supervisor(roi, p)
%   [xc, yc, status, info] = supervisor(roi, p)
%
%   Same interface as cg / wcg / fast_gf / gauss_fit_std, so the experiments
%   and the Simulink model can treat the supervisor as a fifth "method".
%
%   Architecture (user's decision, 2026-11-22): ESTIMATE FIRST, THEN CHOOSE.
%   Cheap image-only estimates decide which ONE method runs, so the cost per
%   star is the estimate plus one method (plus a fallback only on failure).
%
%   info (for the experiments and the report):
%     info.method  - name of the method whose result was returned
%     info.reason  - why it was chosen / why a fallback happened
%     info.snrEst  - the estimated SNR used for the decision
%     info.sigmaEst- the estimated width used for the decision
%     info.nSat    - saturated pixel count
%     info.fallback- true if the first choice failed and another method ran
%     info.firstChoice - the method the rules picked, when a fallback replaced it
%
%   Evidence for the rules (Stage 4 results, this project's sensor model):
%   - FGF ~ GF accuracy, far cheaper; best on narrow, bright spots
%     (sigma 0.5, S >= 5,000: 3-7x better than WCG)
%   - WCG beats FGF on wide or faint spots (sigma >= 1.0) and never fails
%   - GF is the most accurate at low SNR (S 1,000: std ~0.12 px) but iterative
%   - CG is never the best choice in the grid, but it is the cheapest
%
%   Decisions (params_baseline, p.supervisor.*) - tune them on the TUNING seed
%   only, then report every result on the TEST seed:
%     snrEstRule        'peak' or 'box3'        (estimate_snr_roi)
%     snr_switch        estimated SNR below which FGF is not trusted
%     sigma_switch_px   estimated width above which WCG is preferred over FGF
%     lowSnrMethodRule  method for low SNR: 'wcg' (cheap) or 'gauss_fit_std'
%                       (accurate, costly - may not fit the 10 Hz budget)
%     saturation_DN     raw code treated as saturated (check_saturation)
%     outlierRule, centre_tol_px, valid_px_min   (check_result)

% ---- Check decisions are made ----------------------------------------------
if any(isnan([p.supervisor.snr_switch, p.supervisor.sigma_switch_px, p.supervisor.saturation_DN])) || ...
        isempty(p.supervisor.lowSnrMethodRule) || ...
        ~ismember(lower(p.supervisor.lowSnrMethodRule), {'wcg', 'gauss_fit_std'})
    error('supervisor:InvalidParameters', ...
          ['Set p.supervisor.snr_switch, sigma_switch_px and saturation_DN (not NaN), ' ...
           'and lowSnrMethodRule (''wcg'' or ''gauss_fit_std'') in params_baseline.']);
end

xc = NaN;  yc = NaN;  status = 1;
info = struct('method', '', 'reason', '', 'snrEst', NaN, 'sigmaEst', NaN, ...
              'nSat', 0, 'fallback', false, 'firstChoice', '');   % same fields on every call

% ---- 1. Cheap estimates ----------------------------------------------------
[snrEst, estimate] = estimate_snr_roi(roi, p);
info.snrEst = snrEst;
info.sigmaEst = estimate.sigma_px;
[~, info.nSat] = check_saturation(roi, p);

% ---- 2. Choose ONE method --------------------------------------------------
% Ordered rules; the first one that applies wins:
%   a. no signal (snrEst <= 0)       -> return, status 1
%   b. saturated pixels present      -> wcg (it still uses the clipped pixel, so
%                                       expect some bias; excluding saturated pixels
%                                       as [Wan] Sec. 2.4 does is a later improvement)
%   c. snrEst < snr_switch           -> lowSnrMethodRule
%   d. sigmaEst > sigma_switch_px    -> wcg
%   e. otherwise                     -> fast_gf
% If the width can't be estimated, sigma_px is NaN and NaN > threshold is false,
% so such stars go to fast_gf, whose own failure checks then apply.
if snrEst <= 0
    info.reason = 'no signal';
    return
elseif info.nSat > 0
    m = @wcg; info.method = 'wcg'; info.reason = 'saturated pixels';
elseif snrEst < p.supervisor.snr_switch
    info.method = lower(p.supervisor.lowSnrMethodRule);
    m = str2func(info.method); info.reason = 'low SNR';
elseif estimate.sigma_px > p.supervisor.sigma_switch_px
    m = @wcg; info.method = 'wcg'; info.reason = 'wide spot';
else
    m = @fast_gf; info.method = 'fast_gf'; info.reason = 'narrow, adequate SNR';
end

% ---- 3. Run it and check the result ----------------------------------------
if ismember(info.method, {'wcg', 'cg'})        % no 4th output
    [xc, yc, status] = m(roi, p);
    mInfo = struct();
else
    [xc, yc, status, mInfo] = m(roi, p);
end
[ok, why] = check_result(xc, yc, status, mInfo, roi, p);

% ---- 4. Fallback (only on failure) ---------------------------------------------
% WCG never reports failure on its own, so it is the safety net; its result is
% checked too, and the star is reported as failed if even WCG's result fails.
if ok
    status = 0;
elseif ~strcmp(info.method, 'wcg')
    info.fallback    = true;
    info.firstChoice = info.method;
    info.method      = 'wcg';
    info.reason      = [info.reason, ', fallback: ', why];
    [xc, yc, status] = wcg(roi, p);
    [ok, fallbackWhy] = check_result(xc, yc, status, struct(), roi, p);
    if ok
        status = 0;
    else
        xc = NaN;  yc = NaN;  status = 1;
        info.reason = [info.reason, ' (wcg: ', fallbackWhy, ')'];
    end
else
    xc = NaN;  yc = NaN;  status = 1;
    info.reason = [info.reason, ', rejected: ', why];
end

% ---- Self-check ideas (tests/test_supervisor.m) -----------------------------
% - Bright narrow star (sigma 0.5, S 25,000): info.method = 'fast_gf'
% - Wide star (sigma 1.5, S 5,000): 'wcg' (via sigma_switch_px)
% - Faint star (S 1,000): lowSnrMethodRule
% - Saturated (sigma 0.7, S 50,000): the rule-b choice, nSat > 0
% - Over a sweep, the supervisor's RMS error should be at or below the best
%   single method at every setting (the claim of the project), at a cost
%   between WCG's and FGF's. Plot both.
end