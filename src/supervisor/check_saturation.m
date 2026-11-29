function [isSat, nSat, satMask] = check_saturation(roi, p)
% CHECK_SATURATION  Find pixels sitting at the ADC ceiling.
%
%   [isSat, nSat, satMask] = check_saturation(roi, p)
%
%   Inputs
%     roi     : N-by-N background-subtracted ROI in DN
%     p       : parameter struct
%   Outputs
%     isSat   : true if any pixel is saturated
%     nSat    : number of saturated pixels
%     satMask : N-by-N logical, true where saturated
%
%   Why: a clipped pixel reads lower than the true light, which pulls every
%   method's estimate. [Wan] Sec. 2.4 step (1) excludes saturated pixels before
%   fitting. With this sensor the ADC clips before the full well does (~1,034 DN
%   of full well vs a 1,023 DN ceiling), so the ceiling is the ADC maximum.
%
%   The roi is background-subtracted, so the ceiling must be shifted the same
%   way: ceiling_sub = adc_max_DN - (the same mean background subtract_background
%   removes). Reuse that formula; don't retype different numbers.
%
%   Decision: p.supervisor.saturation_DN - the RAW code treated as saturated
%   (e.g. p.sensor.adc_max_DN, or a few DN below it to catch near-clipped
%   pixels). Set it in params_baseline.

% TODO: error if p.supervisor.saturation_DN is NaN
% TODO: meanBackgroundDN = black level + (bg_level_e + enableDark * dark_e) / gain
%       (identical to subtract_background)
% TODO: ceilingSub = p.supervisor.saturation_DN - meanBackgroundDN
% TODO: satMask = roi >= ceilingSub; nSat = nnz(satMask); isSat = nSat > 0
if isnan(p.supervisor.saturation_DN)
    error('check_saturation:InvalidThreshold', ...
        'p.supervisor.saturation_DN must not be NaN.');
end
meanBackgroundDN = p.sensor.black_level_DN + ...
    (p.noise.bg_level_e + p.noise.enableDark * p.noise.dark_e) / p.sensor.gain_e_per_DN;
ceilingSub = p.supervisor.saturation_DN - meanBackgroundDN;
satMask = roi >= ceilingSub;
nSat = nnz(satMask); 
isSat = nSat > 0;

% Self-check: noise-free star, sigma 0.7, S = 50,000 centred (the saturation
% scenario): the peak pixel (~13,780 e- > ~13,355 e- ceiling) is flagged;
% at S = 5,000 nothing is flagged.
end