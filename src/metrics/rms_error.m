function [rmsRadial, rmsX, rmsY, nUsed] = rms_error(xEst, yEst, xTrue, yTrue)
% RMS_ERROR  Root-mean-square centroiding error over the successful trials.

[dx, dy, e] = centroid_error(xEst, yEst, xTrue, yTrue);
ok = ~isnan(e);
nUsed = nnz(ok);
if nUsed > 0
    rmsX = sqrt(mean(dx(ok).^2));
    rmsY = sqrt(mean(dy(ok).^2));
    rmsRadial = sqrt(mean(e(ok).^2));
else
    rmsX = NaN;
    rmsY = NaN;
    rmsRadial = NaN;
end
end