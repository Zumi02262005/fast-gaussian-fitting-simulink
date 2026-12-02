%% test_fgf_solve.m - Fast GF redesign check: 'normal' (5x5 Cholesky, centred) vs 'qr' (as written)

p0 = params_baseline;
tolPx = 1e-6;
rules = {'qr', 'normal'};

%% 1. The 4 board ROIs (embedded/roi_refs.mat)
R = load(fullfile('embedded', 'roi_refs.mat'));
fprintf('Board ROIs:\n');
for k = 1:size(R.rois, 3)
    out = zeros(2, 4);
    for r = 1:2
        q = p0;
        q.centroid.fgfSolveRule = rules{r};
        [xc, yc, st, info] = fast_gf(R.rois(:, :, k), q);
        out(r, :) = [xc yc st info.nPixels];
    end
    d = max(abs(out(2, 1:2) - out(1, 1:2)));
    fprintf('  ROI %d: qr (%.6f, %.6f) st %d n %d | normal st %d n %d | max diff %.1e\n', ...
        k, out(1, 1), out(1, 2), out(1, 3), out(1, 4), out(2, 3), out(2, 4), d);
    assert(out(1, 3) == out(2, 3), 'ROI %d: status differs', k);
    assert(out(1, 3) ~= 0 || d < tolPx, 'ROI %d: centroids differ by %.1e px', k, d);
end

%% 2. Noisy Monte Carlo per setting (same ROI given to both rules)
settings = [0.5 25000; 0.7 5000; 1.5 5000; 0.7 1000; 0.5 2000; 1.0 1000];
nTrials = 500;
rng(3141);
fprintf('\nNoisy trials (%d per setting):\n', nTrials);
fprintf('  sigma      S   statusAgree   fail_qr  fail_normal   maxDiff(px)\n');
allOK = true;
for s = 1:size(settings, 1)
    q = p0;
    q.psf.sigma_px = settings(s, 1);
    q.star.signal_e = settings(s, 2);
    agree = 0;  failQ = 0;  failN = 0;  maxD = 0;
    for t = 1:nTrials
        xT = 4 + rand - 0.5;
        yT = 4 + rand - 0.5;
        roi = subtract_background(apply_noise_chain(generate_spot(q, xT, yT), q), q);
        qq = q;  qq.centroid.fgfSolveRule = 'qr';
        [x1, y1, s1] = fast_gf(roi, qq);
        qq.centroid.fgfSolveRule = 'normal';
        [x2, y2, s2] = fast_gf(roi, qq);
        agree = agree + (s1 == s2);
        failQ = failQ + (s1 ~= 0);
        failN = failN + (s2 ~= 0);
        if s1 == 0 && s2 == 0
            maxD = max(maxD, max(abs([x2 - x1, y2 - y1])));
        end
    end
    ok = (agree == nTrials) && (maxD < tolPx);
    allOK = allOK && ok;
    fprintf('  %4.1f  %6d   %4d/%-4d     %5d    %7d      %9.1e   %s\n', settings(s, 1), ...
        settings(s, 2), agree, nTrials, failQ, failN, maxD, string(ok));
end
if allOK
    fprintf('\nPASS: the normal-equation design reproduces the QR design.\n');
else
    fprintf('\nFAIL: see rows marked false (status mismatch -> check fgfPivotTol; big diff -> check centring / shift back).\n');
end