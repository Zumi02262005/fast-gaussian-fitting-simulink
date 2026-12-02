function [xc, yc, status] = cg(roi, p)
% CG  Centre-of-gravity centroid of a star in the ROI.
%   References: [Liebe] Eq. 9-11 (DN = sum of pixel values; xcm, ycm =
%   coordinate-weighted sums divided by DN).

if isempty(p.centroid.negPixelRule)
    error('cg:noNegPixelRule', 'Set p.centroid.negPixelRule in params_baseline (''clip'' or ''keep'').');
end
if ~ismember(p.centroid.negPixelRule, {'clip', 'keep'})
    error('cg:InvalidNegPixelRule', 'negPixelRule must be ''clip'' or ''keep''.');
end

% ---- Negative pixels -------------------------------------------------------
if strcmp(p.centroid.negPixelRule, 'clip')
    roi = max(roi, 0);
end

% ---- Pixel coordinates -----------------------------------------------------
N = size(roi, 1);
[X, Y] = meshgrid(1:N, 1:N);

% ---- Centre of gravity, [Liebe] Eq. 9-11 ------------------------------------
DN = sum(roi(:));
if DN <= 0
    xc = NaN; yc = NaN; status = 1;
    return;
end
xc = sum(X(:) .* roi(:)) / DN;
yc = sum(Y(:) .* roi(:)) / DN;
status = 0;
end