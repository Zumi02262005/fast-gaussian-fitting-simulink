function [xc, yc, status] = wcg(roi, p)
% WCG  Weighted centre-of-gravity centroid of a star in the ROI.
%   References: [Wan] Eq. 2 and Sec. 1.
if ~isfield(p.centroid, 'wcgWeightRule') || isempty(p.centroid.wcgWeightRule) || ...
        ~strcmpi(p.centroid.wcgWeightRule, 'intensity')
    error('wcg:InvalidWeightRule', 'wcg requires wcgWeightRule = ''intensity''.');
end
if ~isfield(p.centroid, 'negPixelRule') || isempty(p.centroid.negPixelRule) || ...
        ~ismember(lower(p.centroid.negPixelRule), {'clip', 'keep'}) || ...
        strcmpi(p.centroid.negPixelRule, 'keep')
    error('wcg:InvalidNegPixelRule', 'wcg requires negPixelRule = ''clip''.');
end

% ---- Negative pixels -------------------------------------------------------
roi = max(roi, 0);

% ---- Weights ---------------------------------------------------------------
W = roi;
% ---- Pixel coordinates -----------------------------------------------------
N = size(roi, 1);
[X, Y] = meshgrid(1:N, 1:N);

% ---- Weighted centre of gravity, [Wan] Eq. 2 --------------------------------
denominator = sum(W(:) .* roi(:));
if denominator <= 0
    xc = NaN;
    yc = NaN;
    status = 1;
    return;
end
xc = (sum(W(:) .* roi(:) .* X(:)))/denominator;
yc = (sum(W(:) .* roi(:) .* Y(:)))/denominator;
status = 0;
end