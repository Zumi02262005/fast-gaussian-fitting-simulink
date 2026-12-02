function [xc, yc, status, info] = fast_gf(roi, p)
% FAST_GF  Fast Gaussian fitting centroid of a star in the ROI ([Wan] Sec. 2.3-2.4).
if ~isfinite(p.centroid.fgf_T) || ~isfinite(p.centroid.fgf_min_px)
    error('fast_gf:InvalidParameter', 'fgf_T and fgf_min_px must be finite.');
end
if isempty(p.centroid.fgfInitRule) || ~ismember(lower(p.centroid.fgfInitRule), {'top5', 'box3'})
    error('fast_gf:InvalidParameter', 'fgfInitRule must be ''top5'' or ''box3''.');
end
if isempty(p.centroid.fgfSolveRule) || ~ismember(lower(p.centroid.fgfSolveRule), {'qr', 'normal'})
    error('fast_gf:InvalidParameter', 'fgfSolveRule must be ''qr'' or ''normal''.');
end
useNormal = strcmpi(p.centroid.fgfSolveRule, 'normal');

xc = NaN;  yc = NaN;  status = 1;
info = struct('nPixels', 0, 'snr', NaN(size(roi)), 'sigma', [NaN NaN]);

% ---- Pixel coordinates -----------------------------------------------------
N = size(roi, 1);
[X, Y] = meshgrid(1:N, 1:N);
c = (N + 1)/2;

% ---- 0. Candidate pixels ---------------------------------------------------
cand = roi > 0;
if nnz(cand) < p.centroid.fgf_min_px
    return
end
% ---- 1. First step: rough fit and pixel-wise SNR ----------------------------
if strcmpi(p.centroid.fgfInitRule, 'top5')
    candidateIndices = find(cand);
    [~, order] = sort(roi(candidateIndices), 'descend');
    U0 = false(size(cand));
    U0(candidateIndices(order(1:min(5, numel(order))))) = true;
else
    [~, brightestIndex] = max(roi(cand));
    candidateIndices = find(cand);
    brightestIndex = candidateIndices(brightestIndex);
    [row, col] = ind2sub([N N], brightestIndex);
    row = min(max(row, 2), N - 1);
    col = min(max(col, 2), N - 1);
    U0 = false(size(cand));
    U0(row-1:row+1, col-1:col+1) = true;
    U0 = U0 & cand;
end
if useNormal
    [A1, xc1, yc1, sx1, sy1, ok] = fgfFitNormal(roi(U0), X(U0), Y(U0), c, p.centroid.fgfPivotTol);
else
    [A1, xc1, yc1, sx1, sy1, ok] = fgfFit(roi(U0), X(U0), Y(U0));
end
if ~ok, status = 3; return; end
S_hat = A1 * exp(-((X - xc1).^2/(2*sx1^2) + (Y - yc1).^2/(2*sy1^2)));

N_hat = roi - S_hat;
info.snr = abs(S_hat ./ N_hat);

% ---- 2. Second step: reselect pixels and fit again
U = cand & (info.snr > p.centroid.fgf_T);
if nnz(U) < p.centroid.fgf_min_px
    status = 2;
    return
end
if useNormal
    [~, xc, yc, sx, sy, ok] = fgfFitNormal(roi(U), X(U), Y(U), c, p.centroid.fgfPivotTol);
else
    [~, xc, yc, sx, sy, ok] = fgfFit(roi(U), X(U), Y(U));
end
if ~ok
    status = 3;
    return
end
info.nPixels = nnz(U);
info.sigma = [sx, sy];
status = 0;
end

% ==== Local functions =======================================================
function [A, xc, yc, sx, sy, ok] = fgfFitNormal(I, x, y, c, tol)

A = NaN;  xc = NaN;  yc = NaN;  sx = NaN;  sy = NaN;  ok = false;

xs = x - c;
ys = y - c;

D = [I.*xs.^2, I.*ys.^2, I.*xs, I.*ys, I];
b = -I .* log(I);

M = D' * D;
v = D' * b;
[R, flag] = chol(M);
if flag ~= 0 || min(diag(R).^2 ./ diag(M)) < tol
    return
end
theta = R \ (R' \ v);

[m, n, p, q, k] = deal(theta(1), theta(2), theta(3), theta(4), theta(5));
if m <= 0 || n <= 0
    return
end
xc = -p/(2*m) + c;
yc = -q/(2*n) + c;
sx = sqrt(1/(2*m));
sy = sqrt(1/(2*n));
A = exp(p^2/(4*m) + q^2/(4*n) - k);
ok = true;
end

function [A, xc, yc, sx, sy, ok] = fgfFit(I, x, y)

A = NaN;  xc = NaN;  yc = NaN;  sx = NaN;  sy = NaN;  ok = false;

D = [I .* x.^2, I .* y.^2, I .* x, I .* y, I];
b = -I .* log(I);
if rank(D) < 5
    return
end
theta = D \ b;
[m, n, p, q, k] = deal(theta(1), theta(2), theta(3), theta(4), theta(5));
if m <= 0 || n <= 0
    return
end
xc = -p/(2*m);
yc = -q/(2*n);
sx = sqrt(1/(2*m));
sy = sqrt(1/(2*n));
A = exp(p^2/(4*m) + q^2/(4*n) - k);
ok = true;
end