function [img_DN, img_e_noisy] = apply_noise_chain(img_e, p)
% APPLY_NOISE_CHAIN  Turn expected signal electrons into a digitized ROI in DN.
%   References: [Wei] Table 1 and Eq. 7 (noise terms), Eq. 13 (gain); [CMV4000].

N = size(img_e, 1);

requiredValues = [p.noise.bg_level_e, p.sensor.black_level_DN];
if any(isnan(requiredValues)) || any(cellfun(@isempty, {p.sensor.roundRule, p.noise.fpnRule, p.noise.prnuRule}))
    error('apply_noise_chain:UnsetParameter', 'Required noise and sensor parameters must be set.');
end

if ~strcmp(p.noise.fpnRule, 'random') || ~strcmp(p.noise.prnuRule, 'random')
    error('apply_noise_chain:UnsupportedRule', ...
        'Only random FPN and PRNU rules are supported.');
end

% ---- 1. Dark charge and background (expected electrons per pixel) ----------
dark = p.noise.dark_e * p.noise.enableDark;
light = img_e + p.noise.bg_level_e;

% ---- 2. PRNU (prnuRule = 'random') -----------------------------------------
prnuMultiplier = 1 + p.noise.prnu * randn(N, N);
expected = light .* prnuMultiplier + dark;

% ---- 3. Shot noise ---------------------------------------------------------
if p.noise.enableShot
    collectedElectrons = poissrnd(max(expected, 0));
else
    collectedElectrons = expected;
end

% ---- 4. Full-well clip -----------------------------------------------------
collectedElectrons = min(collectedElectrons, p.sensor.full_well_e);

% ---- 5. FPN and read noise (fpnRule = 'random') -----------------------------
fpnOffset = p.noise.fpn_e * randn(N, N);
readNoise = p.noise.read_noise_e * randn(N, N) * p.noise.enableRead;
img_e_noisy = collectedElectrons + fpnOffset + readNoise;

% ---- 6. Gain, black level, rounding ----------------------------------------
dnContinuous = img_e_noisy / p.sensor.gain_e_per_DN + p.sensor.black_level_DN;
if p.noise.enableQuant
    if strcmp(p.sensor.roundRule, 'round')
        dnContinuous = round(dnContinuous);
    elseif strcmp(p.sensor.roundRule, 'floor')
        dnContinuous = floor(dnContinuous);
    else
        error('apply_noise_chain:roundRule', 'Unknown roundRule "%s". Use round or floor.', p.sensor.roundRule);
    end
end

% ---- 7. ADC clip -----------------------------------------------------------
img_DN = min(max(dnContinuous, 0), p.sensor.adc_max_DN);
end