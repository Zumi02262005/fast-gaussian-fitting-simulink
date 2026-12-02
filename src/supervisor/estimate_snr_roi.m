function [snrEst, est] = estimate_snr_roi(roi, p)
% ESTIMATE_SNR_ROI  Cheap SNR (and spot-width) estimate from the image alone.

% ---- Check decisions are made ----------------------------------------------
rule = lower(p.supervisor.snrEstRule);              % char, not string (code generation)
if ~any(strcmp(rule, {'peak', 'box3'}))
    error('estimate_snr_roi:snrEstRule', 'p.supervisor.snrEstRule must be ''peak'' or ''box3''.');
end

snrEst = NaN;
est = struct('peak_DN', NaN, 'signal_e', NaN, 'sigma_px', NaN);   % initialise FIRST

% ---- Known noise (electrons), same terms and switches as compute_snr -------
g = p.sensor.gain_e_per_DN;
sigma0Sq = p.noise.fpn_e^2;                                         % FPN (0 turns it off)
if p.noise.enableDark && p.noise.enableShot
    sigma0Sq = sigma0Sq + p.noise.dark_e;                           % dark shot noise
end
if p.noise.enableRead,  sigma0Sq = sigma0Sq + p.noise.read_noise_e^2; end
if p.noise.enableQuant, sigma0Sq = sigma0Sq + g^2 / 12;              end
bgVarE = p.noise.bg_level_e;                                        % Poisson background

% ---- Signal ------------------------------------------------------------------
[peakDn, linearIndex] = max(roi(:));
[row, col] = ind2sub(size(roi), linearIndex);
est.peak_DN = peakDn;
if strcmp(rule, 'peak')
    signalE = max(peakDn, 0) * g;
    pixelCount = 1;
else
    rows = max(1, row - 1):min(size(roi, 1), row + 1);
    cols = max(1, col - 1):min(size(roi, 2), col + 1);
    signalE = sum(max(roi(rows, cols), 0), 'all') * g;
    pixelCount = numel(rows) * numel(cols);
end
est.signal_e = signalE;
if signalE <= 0
    snrEst = 0;
    return
end
snrEst = signalE / sqrt(signalE + pixelCount * (bgVarE + sigma0Sq));

% ---- Width (second moments) --------------------------------------------------
clippedRoi = max(roi, 0);
totalSignal = sum(clippedRoi, 'all');
if totalSignal > 0
    [xGrid, yGrid] = meshgrid(1:size(roi,2), 1:size(roi,1));
    xCenter = sum(clippedRoi .* xGrid, 'all') / totalSignal;
    yCenter = sum(clippedRoi .* yGrid, 'all') / totalSignal;
    varX = sum(clippedRoi .* (xGrid - xCenter).^2, 'all') / totalSignal - 1/12;
    varY = sum(clippedRoi .* (yGrid - yCenter).^2, 'all') / totalSignal - 1/12;
    varianceMean = mean([varX, varY]);
    if varianceMean > 0, est.sigma_px = sqrt(varianceMean); end
end
end