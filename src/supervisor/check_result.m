function [ok, why] = check_result(xc, yc, status, info, roi, p)
% CHECK_RESULT  Sanity check on a centroid before the supervisor accepts it.

rule = lower(p.supervisor.outlierRule);             % char, not string (code generation)
if ~any(strcmp(rule, {'basic', 'full'}))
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
if strcmp(rule, 'full')
    if isfield(info, 'sigma') && any(info.sigma < p.supervisor.sigma_range_px(1) | ...
                                     info.sigma > p.supervisor.sigma_range_px(2))
        ok = false;  why = 'sigma';  return
    end
    if isfield(info, 'nPixels') && info.nPixels < p.supervisor.valid_px_min
        ok = false;  why = 'pixels';  return
    end
end
end