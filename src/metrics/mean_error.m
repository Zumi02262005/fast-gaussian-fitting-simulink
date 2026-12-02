function [meanE, nUsed] = mean_error(xEst, yEst, xTrue, yTrue)
% MEAN_ERROR  Mean Euclidean centroiding error, as [Wan] reports it.
[~, ~, e] = centroid_error(xEst, yEst, xTrue, yTrue);
validErrors = e(~isnan(e));
nUsed = numel(validErrors);
meanE = mean(validErrors, 'omitnan');
end