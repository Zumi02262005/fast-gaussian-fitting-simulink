% RUN_VALIDATION  Lock the model before Stage 6: reproduce [Wan] Sec. 3.3 under Wan's own
% test conditions, and compare the board speed-up with Wan's claim.

p = params_baseline();
methods = {@cg, @wcg, @fast_gf, @gauss_fit_std};
names   = {'CG', 'WCG', 'Fast GF', 'GF'};
nM      = numel(methods);
nImg    = 10000;
n = 7;  c = (n + 1)/2;  B = 0.7;
rng(p.sim.seed);
checks = cell(0, 2);

%% V1 - [Wan] Sec. 3.3.1, Fig. 4: error vs sub-pixel position (S-curve)
r = 0.5;  sg = 0.001;
positions = linspace(c - 0.5, c + 0.5, 21);
v1MeanE = NaN(numel(positions), nM);  v1BiasX = NaN(numel(positions), nM);  v1Fail = v1MeanE;
fprintf('V1: %d positions x %d images\n', numel(positions), nImg);
for iP = 1:numel(positions)
    xE = NaN(nImg, nM);  yE = NaN(nImg, nM);
    for iI = 1:nImg
        roi = wanRoi(n, positions(iP), c, B, r, sg);
        for m = 1:nM
            [xE(iI, m), yE(iI, m)] = methods{m}(roi, p);
        end
    end
    for m = 1:nM
        s = error_summary(xE(:, m), yE(:, m), positions(iP) * ones(nImg, 1), c * ones(nImg, 1));
        v1MeanE(iP, m) = s.meanE;  v1BiasX(iP, m) = s.biasX;  v1Fail(iP, m) = s.failRate;
    end
end
amp = max(abs(v1BiasX), [], 1);
checks(end + 1, :) = {'V1 WCG S-curve > CG S-curve', amp(2) > amp(1)};
checks(end + 1, :) = {'V1 Fast GF and GF flat (< 20% of CG''s S-curve)', max(amp(3:4)) < 0.2 * amp(1)};

%% V2 - [Wan] Sec. 3.3.2, Fig. 5: error vs Gaussian radius (7x7: up to r = 1.5)
radii = 0.5:0.1:1.5;  sg = 0.001;
v2MeanE = NaN(numel(radii), nM);  v2Fail = v2MeanE;
fprintf('V2: %d radii x %d images\n', numel(radii), nImg);
for iR = 1:numel(radii)
    xE = NaN(nImg, nM);  yE = NaN(nImg, nM);  xT = NaN(nImg, 1);  yT = NaN(nImg, 1);
    for iI = 1:nImg
        xT(iI) = c + rand - 0.5;  yT(iI) = c + rand - 0.5;
        roi = wanRoi(n, xT(iI), yT(iI), B, radii(iR), sg);
        for m = 1:nM
            [xE(iI, m), yE(iI, m)] = methods{m}(roi, p);
        end
    end
    for m = 1:nM
        s = error_summary(xE(:, m), yE(:, m), xT, yT);
        v2MeanE(iR, m) = s.meanE;  v2Fail(iR, m) = s.failRate;
    end
end
fits = max(v2MeanE(:, 3:4), [], 2);  centroids = min(v2MeanE(:, 1:2), [], 2);
k05 = find(abs(radii - 0.5) < 1e-9);  kFlat = find(radii >= 1.0 - 1e-9 & radii <= 1.2 + 1e-9);
checks(end + 1, :) = {'V2 CG and WCG >> fits at r = 0.5 (> 2x)', all(v2MeanE(k05, 1:2) > 2 * fits(k05))};
checks(end + 1, :) = {'V2 WCG < CG where they level off (r 1.0-1.2)', all(v2MeanE(kFlat, 2) < v2MeanE(kFlat, 1))};
relV2 = abs(v2MeanE(:, 3) - v2MeanE(:, 4)) ./ v2MeanE(:, 4);
checks(end + 1, :) = {'V2 Fast GF ~= GF at every r (< 20% or < 1e-3 px)', ...
    all(relV2 < 0.2 | abs(v2MeanE(:, 3) - v2MeanE(:, 4)) < 1e-3)};
checks(end + 1, :) = {'V2 fits lowest at every r', all(fits <= centroids)};

%% V3 - [Wan] Sec. 3.3.3, Fig. 6: error vs noise level (r uniform in [0.5, 1.2])
sgs = 0:0.002:0.03;
v3MeanE = NaN(numel(sgs), nM);  v3Fail = v3MeanE;  v3MedianE = v3MeanE;  v3P95E = v3MeanE;
fprintf('V3: %d noise levels x %d images\n', numel(sgs), nImg);
for iS = 1:numel(sgs)
    xE = NaN(nImg, nM);  yE = NaN(nImg, nM);  xT = NaN(nImg, 1);  yT = NaN(nImg, 1);
    for iI = 1:nImg
        xT(iI) = c + rand - 0.5;  yT(iI) = c + rand - 0.5;
        rr = 0.5 + 0.7 * rand;
        roi = wanRoi(n, xT(iI), yT(iI), B, rr, sgs(iS));
        for m = 1:nM
            [xE(iI, m), yE(iI, m)] = methods{m}(roi, p);
        end
    end
    for m = 1:nM
        s = error_summary(xE(:, m), yE(:, m), xT, yT);
        v3MeanE(iS, m) = s.meanE;  v3Fail(iS, m) = s.failRate;
        v3MedianE(iS, m) = s.medianE;  v3P95E(iS, m) = s.p95E;
    end
end
kLow = find(abs(sgs - 0.002) < 1e-12);  kHigh = find(sgs >= 0.01 - 1e-12);  kNoisy = find(sgs > 0);
checks(end + 1, :) = {'V3 every method worse at sg 0.03 than at 0.002', all(v3MeanE(end, :) > v3MeanE(kLow, :))};
checks(end + 1, :) = {'V3 WCG worse than CG at low noise (sg 0.002)', v3MeanE(kLow, 2) > v3MeanE(kLow, 1)};
checks(end + 1, :) = {'V3 WCG better than CG at high noise (sg >= 0.01)', all(v3MeanE(kHigh, 2) < v3MeanE(kHigh, 1))};
relV3 = abs(v3MeanE(kNoisy, 3) - v3MeanE(kNoisy, 4)) ./ v3MeanE(kNoisy, 4);
checks(end + 1, :) = {'V3 Fast GF ~= GF at every sg > 0 (< 20% or < 1e-3 px)', ...
    all(relV3 < 0.2 | abs(v3MeanE(kNoisy, 3) - v3MeanE(kNoisy, 4)) < 1e-3)};
% Diagnostic (not a pass/fail): is a Fast GF vs GF gap driven by a few wild fits (medians agree)
% or by a general accuracy loss (medians differ too)? Also print the failure rates.
fprintf('\nV3 Fast GF vs GF per noise level (mean / median / p95 error, px; failure rate):\n');
fprintf('   sg     FGF mean  GF mean  diff%%  | FGF med  GF med  diff%% | FGF p95  GF p95 | fail FGF  GF\n');
for iS = kNoisy
    fprintf('  %.3f   %.4f   %.4f  %+5.0f%% | %.4f   %.4f  %+5.0f%% | %.4f   %.4f | %.3f  %.3f\n', sgs(iS), ...
        v3MeanE(iS, 3), v3MeanE(iS, 4), 100 * (v3MeanE(iS, 3) / v3MeanE(iS, 4) - 1), ...
        v3MedianE(iS, 3), v3MedianE(iS, 4), 100 * (v3MedianE(iS, 3) / v3MedianE(iS, 4) - 1), ...
        v3P95E(iS, 3), v3P95E(iS, 4), v3Fail(iS, 3), v3Fail(iS, 4));
end
checks(end + 1, :) = {'V3 fits lowest at every sg', ...
    all(max(v3MeanE(:, 3:4), [], 2) <= min(v3MeanE(:, 1:2), [], 2))};

%% V5 - speed: Wan's "about 15x faster than GF" vs the board (no new runs)
mc = p.proc.methodCycles;
itRange = 5:9;
ratioBoard = (mc.gauss_fit_std.fixed + mc.gauss_fit_std.perIter * itRange) / 51000;
fprintf('\nV5: GF / Fast GF cycles on the board for %s iterations: %s (Wan ~15x on a desktop)\n', ...
        mat2str(itRange), mat2str(round(ratioBoard, 1)));

%% Summary + figures + save
fprintf('\n==== Validation against [Wan] Sec. 3.3 (%d images per point) ====\n', nImg);
for k = 1:size(checks, 1)
    fprintf('  %-4s %s\n', string(ifElse(checks{k, 2}, 'PASS', 'FAIL')), checks{k, 1});
end
fprintf('Fast GF failure rate: V1 max %.4f, V2 max %.4f, V3 max %.4f (Wan does not report failures)\n', ...
        max(v1Fail(:, 3)), max(v2Fail(:, 3)), max(v3Fail(:, 3)));

outFig = fullfile('results', 'figures');  outVal = fullfile('results', 'validation');
if ~isfolder(outFig), mkdir(outFig); end
if ~isfolder(outVal), mkdir(outVal); end
mk = {'-o', '-s', '-^', '-d'};
f1 = figure('Name', 'V1 S-curve', 'Color', 'w');
hold on; for m = 1:nM, plot(positions - c, v1BiasX(:, m), mk{m}, 'LineWidth', 1.2); end; hold off;
grid on; xlabel('true x - pixel centre (px)'); ylabel('mean x error (px)');
title('V1 ([Wan] Fig. 4): error vs sub-pixel position, r = 0.5'); legend(names, 'Location', 'best');
f2 = figure('Name', 'V2 radius', 'Color', 'w');
semilogy(radii, v2MeanE, 'LineWidth', 1.2); grid on;
xlabel('Gaussian radius r (px)'); ylabel('mean error (px)');
title('V2 ([Wan] Fig. 5): error vs radius (7x7 ROI)'); legend(names, 'Location', 'best');
f3 = figure('Name', 'V3 noise', 'Color', 'w');
plot(sgs, v3MeanE, 'LineWidth', 1.2); grid on;
xlabel('noise \sigma_g (normalised)'); ylabel('mean error (px)');
title('V3 ([Wan] Fig. 6): error vs noise'); legend(names, 'Location', 'northwest');
exportgraphics(f1, fullfile(outFig, 'val_V1_scurve.png'), 'Resolution', 300);
exportgraphics(f2, fullfile(outFig, 'val_V2_radius.png'), 'Resolution', 300);
exportgraphics(f3, fullfile(outFig, 'val_V3_noise.png'), 'Resolution', 300);
save(fullfile(outVal, 'run_validation.mat'), 'positions', 'v1MeanE', 'v1BiasX', 'v1Fail', ...
     'radii', 'v2MeanE', 'v2Fail', 'sgs', 'v3MeanE', 'v3Fail', 'v3MedianE', 'v3P95E', 'checks', 'ratioBoard', 'nImg', 'names');
fprintf('Saved results/validation/run_validation.mat and results/figures/val_V*.png\n');

%% ---- Local functions --------------------------------------------------------
function roi = wanRoi(N, xc, yc, B, r, sg)
% Wan's test image: point-sampled Gaussian of peak B and radius r plus N(0, sg^2) noise.
[X, Y] = meshgrid(1:N, 1:N);
roi = B * exp(-((X - xc).^2 + (Y - yc).^2) / (2 * r^2)) + sg * randn(N);
end

function out = ifElse(cond, a, b)
if cond, out = a; else, out = b; end
end
