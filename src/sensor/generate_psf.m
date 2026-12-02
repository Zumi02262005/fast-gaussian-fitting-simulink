function I = generate_psf(dx, dy, p)
%% GENERATE_PSF  PSF intensity at offsets (dx, dy) from the true centroid.
if ~isequal(size(dx), size(dy))
    error('generate_psf:sizeMismatch', 'dx and dy must have the same size.');
end
if ~isfield(p.psf, 'sigma_px') || ~isscalar(p.psf.sigma_px) || ~(p.psf.sigma_px > 0)
    error('generate_psf:invalidSigma', 'p.psf.sigma_px must be a positive scalar.');
end

% ---- Shared width ----------------------------------------------------------
fwhm_px = p.psf.fwhm_factor * p.psf.sigma_px;

r = hypot(dx, dy);

% ---- Model-specific intensity ----------------------------------------------
switch lower(p.psf.modelRule)
    case 'gaussian'
        sigma_px = p.psf.sigma_px;
        I = exp(-r.^2/(2*sigma_px^2))/(2*pi*sigma_px^2);

    case 'moffat'
        moffat_beta = p.psf.moffat_beta;
        if ~isscalar(moffat_beta) || ~(moffat_beta > 1)
            error('generate_psf:invalidMoffatBeta', ...
                'p.psf.moffat_beta must be a scalar greater than 1.');
        end
        moffat_alpha = fwhm_px / (2 * sqrt(2^(1/moffat_beta) - 1));
        I = (moffat_beta - 1) / (pi * moffat_alpha^2) .* ...
            (1 + (r ./ moffat_alpha).^2).^(-moffat_beta);

    case 'airy'
        airy_k = 2 * 1.616339948310703 / fwhm_px; 
        x = airy_k * r;
        I = ones(size(r));                      
        nz = x ~= 0;
        I(nz) = (2 * besselj(1, x(nz)) ./ x(nz)).^2;
        I = I * airy_k^2 / (4 * pi);           

    otherwise
        error('generate_psf:unknownModel', ...
            'Unknown PSF model "%s". Use gaussian, moffat or airy.', p.psf.modelRule);
end
end