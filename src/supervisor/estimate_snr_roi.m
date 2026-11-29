function [snrEst, est] = estimate_snr_roi(roi, p)
% ESTIMATE_SNR_ROI  Cheap SNR (and spot-width) estimate from the image alone.
%
%   [snrEst, est] = estimate_snr_roi(roi, p)
%
%   Inputs
%     roi    : N-by-N background-subtracted ROI in DN (subtract_background)
%     p      : parameter struct from params_baseline
%
%   Outputs
%     snrEst : estimated SNR of the star, under p.supervisor.snrEstRule
%     est    : struct with what the supervisor may also use:
%              est.peak_DN   brightest pixel value
%              est.signal_e  signal used for the SNR (electrons)
%              est.sigma_px  rough spot width from second moments (see below)
%
%   This is the ESTIMATED SNR: computed from the image plus quantities the
%   processor really knows (gain, black level, the noise floor of the sensor,
%   the known background). It must NOT use the true signal or the truth SNR
%   from compute_snr - the processor never sees those.
%
%   Why this works without fitting: the background is 'known' (bgSubtractionRule),
%   so the per-pixel noise floor sigma_0 (read + FPN + dark shot + quantization,
%   [Wei] Eq. 7) is known in advance. Only the star's own shot noise depends on
%   the image, and that is estimated from the signal itself.
%
%   snrEstRule (DECISION, params_baseline):
%     'peak' : SNR of the brightest pixel
%                signal_e = peak_DN * gain
%                snr = signal_e / sqrt(signal_e + bgVar_e + sigma0^2)
%     'box3' : SNR of the 3x3 sum around the brightest pixel (uses more light,
%              less sensitive to where the star sits inside the pixel)
%                signal_e = sum of the 3x3 block (clipped at 0) * gain
%                snr = signal_e / sqrt(signal_e + 9 * (bgVar_e + sigma0^2))
%   where bgVar_e = p.noise.bg_level_e (Poisson background) and
%   sigma0^2 = noise floor variance with the same switches as apply_noise_chain
%   (reuse the five-term idea from compute_snr: dark, read, FPN, quantization).
%
%   Width estimate (optional but useful: WCG beats FGF for sigma >= 1.0):
%     second moment of the clipped ROI about its CG centroid,
%       var_x = sum(I .* (X - xcg).^2) / sum(I) - 1/12   (1/12 = pixel-width correction)
%     est.sigma_px = sqrt(mean of var_x and var_y), NaN if not positive.
%     Noise in the faint border pixels inflates it - check against the truth
%     sigma before trusting a threshold on it.

% ---- Check decisions are made ----------------------------------------------
rule = lower(string(p.supervisor.snrEstRule));
if ~ismember(rule, ["peak", "box3"])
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
if rule == "peak"
    signalE = max(peakDn, 0) * g;
    pixelCount = 1;
else
    % 3x3 around the brightest pixel, shrunk (not shifted) at the ROI edge;
    % pixelCount keeps the noise term consistent with the pixels summed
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


% ---- Self-check (noise-free spot, centred, sigma 0.7, all noise flags ON in p
%      so sigma0^2 ~ 1,421 e-^2; feed the CLEAN roi so only the formula is tested) --
%   S       'peak'   'box3'
%   1,000    6.7      8.0
%   2,000   12.4     15.5
%   5,000   26.0     35.4
%  25,000   75.6    123.1
% Then compare with the truth SNR (compute_snr) on noisy trials: the estimate
% should track it (scatter plot); that plot justifies using it for decisions.
end