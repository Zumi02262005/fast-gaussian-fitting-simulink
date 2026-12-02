function [img_e, xc, yc] = generate_spot(p, xc, yc)
% GENERATE_SPOT  Expected (noise-free) signal electrons per pixel for one star in the ROI.

N = p.sensor.roi_size_px;
S = p.star.signal_e;

% ---- Error Detection ----------------------------------------------
if isempty(p.sensor.pixelCoordRule)
    error('generate_spot:pixelCoordRuleEmpty', 'pixelCoordRule should not be empty');
end

% ---- True centroid ---------------------------------------------------------

if nargin < 3
    c  = (N + 1) / 2;  
    xc = c + (rand - 0.5);
    yc = c + (rand - 0.5);
end

% ---- Pixel edges -----------------------------------------------------------

img_e = zeros(N, N);
v_center = 1:N;
x_left = v_center - 0.5;
x_right = v_center + 0.5;
y_low = v_center - 0.5;
y_high = v_center + 0.5;

% ---- Fraction of the PSF falling on each pixel ([Wei] Eq. 6) ----------------
switch lower(p.psf.modelRule)
    case 'gaussian'
        sigma = p.psf.sigma_px;
        xFraction = 0.5 * (erf((x_right - xc)/(sigma*sqrt(2))) - erf((x_left - xc)/(sigma*sqrt(2))));
        yFraction = 0.5 * (erf((y_high - yc)/(sigma*sqrt(2))) - erf((y_low - yc)/(sigma*sqrt(2))));
        fraction = yFraction(:) * xFraction;
        img_e = S * fraction;

    case {'moffat', 'airy'}
        g = p.psf.subpixel_grid_n;
        if ~isscalar(g) || isnan(g) || g < 1 || g ~= floor(g)
            error('generate_spot:invalidSubpixelGrid', ...
                'subpixel_grid_n must be a positive integer.');
        end
        offsets = ((1:g) - 0.5) / g - 0.5;
        fraction = zeros(N, N);
        for row = 1:N
            for col = 1:N
                [dx, dy] = meshgrid((v_center(col) - xc) + offsets, (row - yc) + offsets);
                fraction(row, col) = mean(generate_psf(dx, dy, p), 'all');
            end
        end
        img_e = S * fraction;

    otherwise
        error('generate_spot:unknownModel', 'Unknown PSF model "%s".', p.psf.modelRule);
end
end