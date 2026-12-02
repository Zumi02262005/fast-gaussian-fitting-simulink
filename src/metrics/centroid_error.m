function [dx, dy, e] = centroid_error(xEst, yEst, xTrue, yTrue)
% CENTROID_ERROR  Per-trial centroiding error ([Wan] Eq. 23).
if ~isequal(numel(xEst), numel(yEst), numel(xTrue), numel(yTrue))
    error('centroid_error:SizeMismatch', 'All inputs must have the same number of elements.');
end
xEst = xEst(:); yEst = yEst(:); xTrue = xTrue(:); yTrue = yTrue(:);
dx = xEst - xTrue; dy = yEst - yTrue; e = hypot(dx, dy);
end