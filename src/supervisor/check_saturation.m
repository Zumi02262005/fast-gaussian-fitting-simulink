function [isSat, nSat, satMask] = check_saturation(roi, p)
% CHECK_SATURATION  Find pixels sitting at the ADC ceiling.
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
end