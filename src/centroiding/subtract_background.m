function roi = subtract_background(img_DN, p)
% SUBTRACT_BACKGROUND  Remove the known black level and background from a digitized ROI.
if ~strcmpi(p.noise.bgSubtractionRule, 'known')
    error('subtract_background:UnsupportedRule', ...
        'Only the known background subtraction rule is supported.');
end

% ---- Mean background in DN -------------------------------------------------
meanBackgroundDN = p.sensor.black_level_DN + ...
    (p.noise.bg_level_e + p.noise.enableDark * p.noise.dark_e) / p.sensor.gain_e_per_DN;

% ---- Subtract --------------------------------------------------------------
roi = img_DN - meanBackgroundDN;
end