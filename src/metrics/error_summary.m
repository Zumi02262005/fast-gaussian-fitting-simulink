function s = error_summary(xEst, yEst, xTrue, yTrue)
% ERROR_SUMMARY  All accuracy metrics for one method at one setting, in one struct.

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
end