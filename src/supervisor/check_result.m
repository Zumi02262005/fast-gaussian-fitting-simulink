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
%   supervisor's last line of defence. Which checks to use is p.supervisor.outlierRule
%   (DECISION). Candidates:
%     1. status ~= 0                          -> 'status'
%     2. NaN centroid                         -> 'nan'
%     3. centroid outside the central region: |xc - c| or |yc - c| above
%        p.supervisor.centre_tol_px (c = (N+1)/2; the true star is always
%        inside the central pixel, so > ~1 px off is clearly wrong)   -> 'off-centre'
%     4. fitted width implausible (FGF/GF info.sigma outside a range, e.g.
%        0.3-2.5 px)                         -> 'sigma'
%     5. too few pixels used (FGF info.nPixels < p.supervisor.valid_px_min) -> 'pixels'
%   outlierRule could be e.g. 'basic' (1-3) or 'full' (1-5).

% TODO: error if p.supervisor.outlierRule is empty / unknown
% TODO: c = (size(roi, 1) + 1) / 2
% TODO: run the checks in order; on the first failure set ok = false, why = its
%       name, and return. Checks 4-5 only apply when info has those fields
%       (isfield(info, 'sigma'), isfield(info, 'nPixels')).
ok = false;  why = 'not written';   % TODO: replace

% Self-check: a good FGF result at (4.3, 4.0) -> ok; (6.5, 4.0) -> 'off-centre';
% status 2 -> 'status'.
end