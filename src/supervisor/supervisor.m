function [xc, yc, status, info] = supervisor(roi, p)
% SUPERVISOR  SNR-aware choice of centroiding method for one star (Option A).
%
% Code-generation port (2026-12-02): same rules, thresholds, checks and fallback
% as before (original kept in supervisor.m.bak and tests/supervisor_orig.m).
% Mechanical changes only, so the board's C compiler accepts it:
%   - method chosen as a numeric ID + switch (no function handles / str2func)
%   - one fixed-type mInfo (sigma, nPixels; NaN = the method doesn't report it)
%   - text fields (info.method, reason, firstChoice) are built only in MATLAB
%     (reasonId 1 saturated, 2 low SNR, 3 wide spot, 4 narrow + adequate SNR)
%   - info.methodId: 1 cg, 2 wcg, 3 fast_gf, 4 gauss_fit_std, 0 none

if any(isnan([p.supervisor.snr_switch, p.supervisor.sigma_switch_px, p.supervisor.saturation_DN])) || ...
        isempty(p.supervisor.lowSnrMethodRule) || ...
        ~ismember(lower(p.supervisor.lowSnrMethodRule), {'wcg', 'gauss_fit_std'})
    error('supervisor:InvalidParameters', ...
          ['Set p.supervisor.snr_switch, sigma_switch_px and saturation_DN (not NaN), ' ...
           'and lowSnrMethodRule (''wcg'' or ''gauss_fit_std'') in params_baseline.']);
end
inMatlab = coder.target('MATLAB');   % text fields only here

xc = NaN;  yc = NaN;  status = 1;
info = struct('method', '', 'reason', '', 'snrEst', NaN, 'sigmaEst', NaN, ...
              'nSat', 0, 'fallback', false, 'firstChoice', '', 'methodId', 0);

% ---- 1. Cheap estimates ----------------------------------------------------
[snrEst, estimate] = estimate_snr_roi(roi, p);
info.snrEst = snrEst;
info.sigmaEst = estimate.sigma_px;
[~, info.nSat] = check_saturation(roi, p);

% ---- 2. Choose one method (rules a-e) ----------------------------------------
if snrEst <= 0
    if inMatlab, info.reason = 'no signal'; end
    return
elseif info.nSat > 0
    methodId = 2;  reasonId = 1;      % saturated pixels
elseif snrEst < p.supervisor.snr_switch
    if strcmpi(p.supervisor.lowSnrMethodRule, 'gauss_fit_std')
        methodId = 4;
    else
        methodId = 2;
    end
    reasonId = 2;                     % low SNR
elseif estimate.sigma_px > p.supervisor.sigma_switch_px
    methodId = 2;  reasonId = 3;      % wide spot
else
    methodId = 3;  reasonId = 4;      % narrow, adequate SNR
end
info.methodId = methodId;
if inMatlab
    info.method = methodName(methodId);
    info.reason = reasonName(reasonId);
end

% ---- 3. Run it and check the result ----------------------------------------
[xc, yc, status, mInfo] = runMethod(methodId, roi, p);
[ok, why] = check_result(xc, yc, status, mInfo, roi, p);

% ---- 4. Fallback (only on failure) ---------------------------------------------
if ok
    status = 0;
elseif methodId ~= 2
    info.fallback = true;
    info.methodId = 2;
    if inMatlab
        info.firstChoice = info.method;
        info.method      = 'wcg';
        info.reason      = [info.reason, ', fallback: ', why];
    end
    [xc, yc, status, mInfo] = runMethod(2, roi, p);
    [ok, fallbackWhy] = check_result(xc, yc, status, mInfo, roi, p);
    if ok
        status = 0;
    else
        xc = NaN;  yc = NaN;  status = 1;
        if inMatlab, info.reason = [info.reason, ' (wcg: ', fallbackWhy, ')']; end
    end
else
    xc = NaN;  yc = NaN;  status = 1;
    if inMatlab, info.reason = [info.reason, ', rejected: ', why]; end
end
end

% ==== Local functions =======================================================
function [xc, yc, status, mInfo] = runMethod(methodId, roi, p)
% RUNMETHOD  Call one centroider; mInfo has the same fields for every method
%   (NaN where the method doesn't report it, so check_result skips that check).
mInfo = struct('sigma', [NaN NaN], 'nPixels', NaN);
switch methodId
    case 1
        [xc, yc, status] = cg(roi, p);
    case 2
        [xc, yc, status] = wcg(roi, p);
    case 3
        [xc, yc, status, fInfo] = fast_gf(roi, p);
        mInfo.sigma = fInfo.sigma;
        mInfo.nPixels = fInfo.nPixels;
    otherwise
        [xc, yc, status, gInfo] = gauss_fit_std(roi, p);
        mInfo.sigma = gInfo.sigma;
end
end

function name = reasonName(reasonId)
% REASONNAME  Text for info.reason (MATLAB only); same wording as before.
switch reasonId
    case 1, name = 'saturated pixels';
    case 2, name = 'low SNR';
    case 3, name = 'wide spot';
    otherwise, name = 'narrow, adequate SNR';
end
end

function name = methodName(methodId)
% METHODNAME  Text name for info.method (MATLAB only).
switch methodId
    case 1, name = 'cg';
    case 2, name = 'wcg';
    case 3, name = 'fast_gf';
    case 4, name = 'gauss_fit_std';
    otherwise, name = '';
end
end
