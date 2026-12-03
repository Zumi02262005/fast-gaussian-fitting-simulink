function [xc, yc, status, info] = gauss_fit_std(roi, p)
% GAUSS_FIT_STD  Standard Gaussian fitting centroid (nonlinear least squares, [Wan] Eq. 4-5).
%   References: [Wan] Eq. 4-5 and Sec. 2.2; LM: Moré (1978), cited by [Wan] as ref. [18].

% ---- Check decisions are made ----------------------------------------------
centroidP = p.centroid;

numericFields = [ ...
    centroidP.gf_tol_px, ...
    centroidP.gf_max_iter, ...
    centroidP.gf_lambda0, ...
    centroidP.gf_lambda_factor, ...
    centroidP.gf_sigma0_px];

if any(isnan(numericFields))
    error('gauss_fit_std:InvalidParameter', 'Centroid Gaussian-fit parameters must not be NaN.');
end

if isempty(centroidP.gfSolverRule) || ~strcmpi(centroidP.gfSolverRule, 'lm')
    error('gauss_fit_std:InvalidParameter', 'gfSolverRule must be ''lm''.');
end

if isempty(centroidP.gfInitGuessRule) || ~strcmpi(centroidP.gfInitGuessRule, 'wcg')
    error('gauss_fit_std:InvalidParameter', 'gfInitGuessRule must be ''wcg''.');
end

if isempty(centroidP.negPixelRule) || ~strcmpi(centroidP.negPixelRule, 'clip')
    error('gauss_fit_std:InvalidParameter', ...
          'negPixelRule must be ''clip'' (the wcg initial guess does not accept ''keep'').');
end

if centroidP.gf_tol_px <= 0 || centroidP.gf_max_iter < 1 || centroidP.gf_lambda0 <= 0 || ...
        centroidP.gf_lambda_factor <= 1 || centroidP.gf_sigma0_px <= 0
    error('gauss_fit_std:InvalidParameter', 'Gaussian-fit parameters must be positive and valid.');
end

xc = NaN;
yc = NaN;
status = 1;
info = struct('iterations', 0, 'A', NaN, 'sigma', [NaN NaN]);

% ---- Pixels as column vectors ----------------------------------------------
% roi = double(roi);
roi(roi < 0) = 0;

[nRows, nCols] = size(roi);
[X, Y] = meshgrid(1:nCols, 1:nRows);

I = roi(:);
x = X(:);
y = Y(:);

% ---- Initial guess ----------------------------------------------------------
[x0, y0, st0] = wcg(roi, p);
if st0 ~= 0
    return
end

t = [max(I); x0; y0; centroidP.gf_sigma0_px; centroidP.gf_sigma0_px];
S = gaussModel(t, x, y);
cost = sum((I - S).^2);
lambda = centroidP.gf_lambda0;
lambdaFactor = centroidP.gf_lambda_factor;
tol = centroidP.gf_tol_px;

% ---- Levenberg-Marquardt loop ----------------------------------------------
for it = 1:centroidP.gf_max_iter
    [S, J] = gaussModel(t, x, y);
    r = I - S;

    H = J' * J;
    grad = J' * r;

    dampedH = H + lambda * diag(diag(H));
    if rcond(dampedH) < 1e-12
        info.iterations = it;
        info.A = t(1);
        info.sigma = t(4:5).';
        status = 3;
        return
    end

    d = dampedH \ grad;
    tNew = t + d;

    if tNew(4) <= 0 || tNew(5) <= 0
        lambda = lambda * lambdaFactor;
        continue
    end

    Snew = gaussModel(tNew, x, y);
    costNew = sum((I - Snew).^2);
    tinyStep = abs(d(2)) < tol && abs(d(3)) < tol;

    if costNew < cost 
        t = tNew;
        cost = costNew;
        lambda = lambda / lambdaFactor;
        converged = tinyStep;
    else 
        lambda = lambda * lambdaFactor;
        converged = tinyStep && (costNew - cost) <= 1e-12 * max(cost, eps);
    end

    if converged
        xc = t(2);
        yc = t(3);
        status = 0;
        info.iterations = it;
        info.A = t(1);
        info.sigma = t(4:5).';
        return
    end
end

info.iterations = centroidP.gf_max_iter;
info.A = t(1);
info.sigma = t(4:5).';
status = 4;
end

% ==== Local function ========================================================
function [S, J] = gaussModel(t, x, y)
A = t(1);
xc = t(2);
yc = t(3);
sx = t(4);
sy = t(5);

e = exp(-((x - xc).^2 ./ (2 * sx^2) + (y - yc).^2 ./ (2 * sy^2)));
S = A * e;

if nargout > 1
    dSdA = e;
    dSdxc = S .* (x - xc) ./ (sx^2);
    dSdyc = S .* (y - yc) ./ (sy^2);
    dSdsx = S .* (x - xc).^2 ./ (sx^3);
    dSdsy = S .* (y - yc).^2 ./ (sy^3);

    J = [dSdA, dSdxc, dSdyc, dSdsx, dSdsy];
end
end