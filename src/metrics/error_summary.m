function s = error_summary(xEst, yEst, xTrue, yTrue)
% ERROR_SUMMARY  All accuracy metrics for one method at one setting, in one struct.
%
%   s = error_summary(xEst, yEst, xTrue, yTrue)
%
%   The experiments call this once per (method, setting) and store s, so every
%   table and plot is built from the same numbers.
%
%   Inputs  : as in centroid_error (NaN marks a failed trial)
%   Output struct s:
%     s.nTrials     total trials
%     s.nFailed     trials where the method returned NaN (status ~= 0)
%     s.failRate    nFailed / nTrials
%     s.biasX/Y     mean(dx), mean(dy)            (systematic error, e.g. clip pull)
%     s.stdX/Y      std(dx), std(dy)              (random error)
%     s.rmsRadial   from rms_error                (proposal metric)
%     s.meanE       from mean_error               ([Wan] Sec. 3.3 metric)
%     s.medianE     median(e)                     (robust to the few wild FGF fits)
%     s.p95E        95th percentile of e          (worst-case-ish; no toolbox needed)
%   All statistics are over the successful trials only.
%
%   Why so many: FGF at low S showed std x = 0.56 px but median 0.10 px - a few
%   wild fits dominate the std and RMS. Reporting median, p95 and the failure
%   rate alongside RMS keeps that visible.

[dx, dy, e] = centroid_error(xEst, yEst, xTrue, yTrue);
ok = ~isnan(e);
nTrials = numel(e);
nFailed = sum(~ok);
s = struct('nTrials', nTrials, 'nFailed', nFailed, 'failRate', nFailed / nTrials);
if any(ok)
    usedE = e(ok);
    s.biasX = mean(dx(ok));  s.biasY = mean(dy(ok));
    s.stdX  = std(dx(ok));   s.stdY  = std(dy(ok));
    [s.rmsRadial, s.rmsX, s.rmsY] = rms_error(xEst, yEst, xTrue, yTrue);
    s.meanE   = mean_error(xEst, yEst, xTrue, yTrue);
    s.medianE = median(usedE);
    sortedE   = sort(usedE);
    s.p95E    = sortedE(ceil(0.95 * numel(sortedE)));
else
    [s.biasX, s.biasY, s.stdX, s.stdY, s.rmsRadial, s.rmsX, s.rmsY, ...
     s.meanE, s.medianE, s.p95E] = deal(NaN);
end

% Self-check: run on CG output from test_centroiders' Figure 3 (sigma 0.7,
% S = 5,000, true +0.3 px): biasX ~ -0.04, stdX ~ 0.06, failRate 0,
% and rmsX^2 ~ biasX^2 + stdX^2.

end