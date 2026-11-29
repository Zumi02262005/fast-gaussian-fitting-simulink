function [ok, why] = check_result(xc, yc, status, info, roi, p)
% CHECK_RESULT  Sanity check on a centroid before the supervisor accepts it.
%
%   [ok, why] = check_result(xc, yc, status, info, roi, p)
%
%   Inputs
%     xc, yc, status, info : outputs of the method that ran
%     roi, p               : the ROI and parameters
%   Outputs
%     ok  : true if the estimate passes every enabled check
%     why : short text naming the first failed check ('' if ok) - goes into
%           the supervisor's info.reason so failures can be counted by cause
%
%   CG and WCG never report failure on their own (they return confident wrong
%   answers at low SNR), and Fast GF can return wild fits. This is the
%   supervisor's last line of defence. Which checks run is p.supervisor.outlierRule:
%     'basic' : checks 1-3       'full' : checks 1-5
%     1. status ~= 0                                          -> 'status'
%     2. NaN / Inf centroid                                   -> 'nan'
%     3. |xc - c| or |yc - c| above p.supervisor.centre_tol_px,
%        c = (N+1)/2 (the true star is always inside the central
%        pixel, so > ~1 px off is clearly wrong)              -> 'off-centre'
%     4. fitted width (FGF/GF info.sigma) outside
%        p.supervisor.sigma_range_px                          -> 'sigma'
%     5. too few pixels used (FGF info.nPixels below
%        p.supervisor.valid_px_min)                           -> 'pixels'
%   Checks 4-5 only run when info has those fields (CG/WCG pass struct()).

rule = lower(string(p.supervisor.outlierRule));
if ~ismember(rule, ["basic", "full"])
    error('check_result:InvalidRule', 'Unknown outlierRule "%s". Use basic or full.', rule);
end

ok = true;
why = '';

% ---- Basic checks (1-3) ----------------------------------------------------
if status ~= 0
    ok = false;  why = 'status';  return
end
if any(~isfinite([xc, yc]))
    ok = false;  why = 'nan';  return
end
c = (size(roi, 1) + 1) / 2;
if abs(xc - c) > p.supervisor.centre_tol_px || abs(yc - c) > p.supervisor.centre_tol_px
    ok = false;  why = 'off-centre';  return
end

% ---- Full checks (4-5) -----------------------------------------------------
if rule == "full"
    if isfield(info, 'sigma') && any(info.sigma < p.supervisor.sigma_range_px(1) | ...
                                     info.sigma > p.supervisor.sigma_range_px(2))
        ok = false;  why = 'sigma';  return
    end
    if isfield(info, 'nPixels') && info.nPixels < p.supervisor.valid_px_min
        ok = false;  why = 'pixels';  return
    end
end

% Passed every enabled check: ok = true, why = ''.

% Self-check (outlierRule 'basic'):
%   check_result(4.3, 4.0, 0, struct(), zeros(7), p) -> true, ''
%   check_result(6.5, 4.0, 0, struct(), zeros(7), p) -> false, 'off-centre'
%   check_result(NaN, NaN, 2, struct(), zeros(7), p) -> false, 'status'
% ('full'):
%   info.sigma [3 3]                   -> false, 'sigma'
%   info.sigma [0.7 0.7], nPixels 3    -> false, 'pixels'
end