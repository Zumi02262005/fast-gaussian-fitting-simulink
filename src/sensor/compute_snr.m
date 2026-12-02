function snr = compute_snr(img_e, p)
% COMPUTE_SNR  "Truth" SNR of a star from known model values.
if isempty(p.detect.snrRule)
    error('compute_snr:noRule', 'p.detect.snrRule is not set in params_baseline.');
end

switch lower(p.detect.snrRule)
    case 'wei_eq8'
        % First-type pixel: the brightest expected pixel
        [~, idx] = max(img_e(:));
        [r, c]   = ind2sub(size(img_e), idx);

        % Second-type pixels: neighbours of the brightest pixel
        switch lower(p.detect.neighbourRule)
            case 'four'
                offsets = [-1 0; 1 0; 0 -1; 0 1];      
            case 'eight'
                offsets = [-1 0; 1 0; 0 -1; 0 1; ...
                           -1 -1; -1 1; 1 -1; 1 1];      
            otherwise
                error('compute_snr:neighbourRule', ...
                      'Unknown neighbourRule "%s". Use four or eight.', p.detect.neighbourRule);
        end
        rr = r + offsets(:, 1);
        cc = c + offsets(:, 2);
        inside = rr >= 1 & rr <= size(img_e, 1) & cc >= 1 & cc <= size(img_e, 2); 
        s2nd_e = mean(img_e(sub2ind(size(img_e), rr(inside), cc(inside))));

        % ---- Noise at a second-type pixel, [Wei] Eq. 7 (variances add) ------
        dark_e        = p.noise.dark_e * p.noise.enableDark;
        shotVariance  = p.noise.enableShot * (s2nd_e + p.noise.bg_level_e + dark_e);
        prnuVariance  = (p.noise.prnu * (s2nd_e + p.noise.bg_level_e))^2;
        readVariance  = p.noise.enableRead  * p.noise.read_noise_e^2;
        fpnVariance   = p.noise.fpn_e^2;
        quantVariance = p.noise.enableQuant * p.sensor.gain_e_per_DN^2 / 12;
        totalVariance = shotVariance + prnuVariance + readVariance + fpnVariance + quantVariance;
        snr = s2nd_e / sqrt(totalVariance);

    case 'integrated'
        dark_e        = p.noise.dark_e * p.noise.enableDark;
        shotVariance  = p.noise.enableShot * (img_e + p.noise.bg_level_e + dark_e);
        prnuVariance  = (p.noise.prnu * (img_e + p.noise.bg_level_e)).^2;
        readVariance  = p.noise.enableRead  * p.noise.read_noise_e^2;
        fpnVariance   = p.noise.fpn_e^2;
        quantVariance = p.noise.enableQuant * p.sensor.gain_e_per_DN^2 / 12;
        totalSignal = sum(img_e(:));
        totalVariance = sum(shotVariance + prnuVariance + readVariance + fpnVariance + quantVariance, 'all');
        snr = totalSignal / sqrt(totalVariance);

    otherwise
        error('compute_snr:unknownRule', ...
              'Unknown SNR rule "%s". Use wei_eq8 or integrated.', p.detect.snrRule);
end
end