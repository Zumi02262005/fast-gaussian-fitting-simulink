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
% TODO: error if snr_switch, sigma_switch_px or saturation_DN is NaN, or
%       lowSnrMethodRule is empty / not 'wcg' / 'gauss_fit_std'

xc = NaN;  yc = NaN;  status = 1;
info = struct('method', '', 'reason', '', 'snrEst', NaN, 'sigmaEst', NaN, ...
    'nSat', 0, 'fallback', false);

% ---- 1. Cheap estimates ----------------------------------------------------
% TODO: [snrEst, est] = estimate_snr_roi(roi, p); fill info.snrEst, info.sigmaEst
% TODO: [isSat, nSat] = check_saturation(roi, p); info.nSat

% ---- 2. Choose ONE method --------------------------------------------------
% Write the decision as an ordered list of rules; the first rule that applies
% wins. A starting structure to adapt (your design - change the order or
% rules if your tuning data says so):
%   a. no signal (snrEst <= 0)              -> return status 1, reason 'no signal'
%   b. saturated pixels present             -> ? (decide: the fitting methods
%                                              would need the saturated pixels
%                                              excluded first; WCG is the simple
%                                              choice until that exists)
%   c. snrEst < snr_switch                  -> lowSnrMethodRule
%   d. sigmaEst > sigma_switch_px           -> wcg
%   e. otherwise                            -> fast_gf
% TODO: set a function handle  m = @wcg / @fast_gf / @gauss_fit_std  and
%       info.method / info.reason from the rule that applied

% ---- 3. Run it and check the result ----------------------------------------
% TODO: [xc, yc, status, mInfo] = m(roi, p)   (cg/wcg have no 4th output:
%       call with 3 outputs for them and use struct() as mInfo)
% TODO: [ok, why] = check_result(xc, yc, status, mInfo, roi, p)

% ---- 4. Fallback (only on failure) ---------------------------------------------
% TODO: if ~ok and the method was not already wcg: run wcg instead,
%       info.fallback = true, info.reason = [info.reason ', fallback: ' why]
%       (WCG never reports failure, so it is the safety net; check it too and
%        return status ~= 0 if even WCG's result fails the checks)
% TODO: if ok, status = 0

% ---- Self-check ideas (tests/test_supervisor.m) ------------------------------
% - Bright narrow star (sigma 0.5, S 25,000): info.method = 'fast_gf'
% - Wide star (sigma 1.5, S 5,000): 'wcg' (via sigma_switch_px)
% - Faint star (S 1,000): lowSnrMethodRule
% - Saturated (sigma 0.7, S 50,000): the rule-b choice, nSat > 0
% - Over a sweep, the supervisor's RMS error should be at or below the best
%   single method at every setting (the claim of the project), at a cost
%   between WCG's and FGF's. Plot both.
end