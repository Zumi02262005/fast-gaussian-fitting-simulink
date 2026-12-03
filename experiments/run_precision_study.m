% RUN_PRECISION_STUDY  Stage 7: numeric precision of CG, WCG, Fast GF, GF and the supervisor
% in SINGLE (and optionally fixed point) vs DOUBLE, on a subset of the Stage 6 settings,
% same TEST seed, same ROIs.

p0 = params_baseline();
s0 = params_sweeps();
nTrials    = 2000;
doSup      = true;
doQR       = true;
doFixed    = false;
pivotTols  = [1e-8 1e-6 1e-5 1e-4 1e-3 1e-2];
onlySubset = [];
outDir = fullfile('results', 'precision');
setDir = fullfile(outDir, 'settings_v2');
  figDir = fullfile(outDir, 'figures');
if ~isfolder(setDir), mkdir(setDir); end
if ~isfolder(figDir), mkdir(figDir); end

rates = s0.timing.update_rate_Hz;
baseNames  = {'cg', 'wcg', 'fast_gf', 'gauss_fit_std'};
allMethods = [baseNames, cellstr(compose('sup@%d', rates))];
iSup = 4 + (1:numel(rates));
nMall = numel(allMethods);

%% 1. Setting subset and arms (written by Claude) ---------------------------------------------
% Settings come from the Stage 6 file, so labels, params and seeds are identical.
S6 = load(fullfile('results', 'sweep', 'accuracy_sweep.mat'), 'settings', 'costs', 'budgets', 'nTrials');
settings = S6.settings;
labels = {settings.label};
extraLabels = {'moffat1.5 s0.7 S5k', 'moffat1.5 s0.7 S25k', ...
               'bg k2.5 s0.7 S2k', 'bg k2.5 s0.7 S10k', ...
               'sat s0.7 S50k'};
subset = find(strcmp({settings.scenario}, 'nominal'));
for j = 1:numel(extraLabels)
    k = find(strcmp(labels, extraLabels{j}), 1);
    if isempty(k), error('precision:label', 'Setting "%s" not in accuracy_sweep.mat.', extraLabels{j}); end
    subset(end + 1) = k;
end
todo = 1:numel(subset);
if ~isempty(onlySubset), todo = onlySubset; end
nSet = numel(subset);
fprintf('%d settings (24 nominal + %d stress), %d trials each\n', nSet, numel(extraLabels), nTrials);

% Arms: one way of running the methods. ref = arm it is compared with (same method, same ROI).
hasRaw = isfield(p0.centroid, 'fgfCoordRule');
baseTol = p0.centroid.fgfPivotTol;
mainM = 1:4;
if doSup, mainM = [mainM, iSup]; end
arms = mk('double', 'double', mainM, @(q) q, 'double', baseTol, 'centred', 'normal', []);
arms(end + 1) = mk('single', 'single', mainM, @(q) q, 'double', baseTol, 'centred', 'normal', []);
% Decided single build (2026-12-03): fgfPivotTol and gf_tol_px from params_for_precision
arms(end + 1) = mk('single tuned', 'single', mainM, @(q) params_for_precision(q, 'single'), 'double', ...
                   p0.centroid.fgfPivotTolSingle, 'centred', 'normal', []);
iTuned = numel(arms);
for tolV = pivotTols(pivotTols ~= baseTol)
    for pr = {'double', 'single'}
        arms(end + 1) = mk(sprintf('%s tol %.0e', pr{1}, tolV), pr{1}, 3, ...
            @(q) setfield(q, 'centroid', 'fgfPivotTol', tolV), 'double', tolV, 'centred', 'normal', []);
    end
end
if hasRaw
    arms(end + 1) = mk('double raw', 'double', 3, @(q) setfield(q, 'centroid', 'fgfCoordRule', 'raw'), ...
                       'double', baseTol, 'raw', 'normal', []);
    arms(end + 1) = mk('single raw', 'single', 3, @(q) setfield(q, 'centroid', 'fgfCoordRule', 'raw'), ...
                       'double raw', baseTol, 'raw', 'normal', []);
else
    fprintf('No p.centroid.fgfCoordRule yet (M3) -> raw-coordinate arms skipped.\n');
end
if doQR
    arms(end + 1) = mk('double qr', 'double', 3, @(q) setfield(q, 'centroid', 'fgfSolveRule', 'qr'), ...
                       'double', NaN, 'raw', 'qr', []);
    arms(end + 1) = mk('single qr', 'single', 3, @(q) setfield(q, 'centroid', 'fgfSolveRule', 'qr'), ...
                       'double qr', NaN, 'raw', 'qr', []);
end
if doFixed
    if ~license('test', 'Fixed_Point_Toolbox')
        error('precision:noFixed', 'Fixed-Point Designer licence not available; set doFixed = false.');
    end
    for qq = 1:size(s0.precision.fixed_point_Q, 1)
        wl = s0.precision.fixed_point_Q(qq, 1);  fl = s0.precision.fixed_point_Q(qq, 2);
        arms(end + 1) = mk(sprintf('fixed Q%d.%d', wl, fl), 'fixed', 1:2, @(q) q, ...
                           'double', NaN, 'centred', 'normal', [wl fl]);
    end
end
nA = numel(arms);
armNames = {arms.name};
fprintf('%d arms: %s\n', nA, strjoin(armNames, ' | '));

%% 1b. Smoke test: one ROI through every method, double vs single (run before section 2) ------
st1 = settings(find(strcmp(labels, 'gaussian s0.7 S5k'), 1));
q1 = mergeMissing(st1.p, p0);
rng(1);
[img1, xt1, yt1] = makeScenarioImg(q1, st1);
assert(isequal(img1, round(img1)), 'ADC output is not integer DN -> the single cast is not exact.');
fprintf('\nSmoke test (truth %.4f, %.4f):\n%-15s %-8s %-8s %12s\n', xt1, yt1, 'method', 'dbl cls', 'sgl cls', '|s - d| px');
for m = 1:nMall
    [xd, yd, ~, ~, cD] = runMethod(allMethods{m}, castRoi(img1, arms(1), q1), q1);
    [xs, ys, ~, ~, cS] = runMethod(allMethods{m}, castRoi(img1, arms(2), q1), q1);
    fprintf('%-15s %-8s %-8s %12.3g\n', allMethods{m}, cD, cS, hypot(xs - xd, ys - yd));
    if ~strcmp(cS, 'single')
        warning('precision:class', '%s returns %s for a single ROI -> it still runs in double (M1?).', ...
                allMethods{m}, cS);
    end
end

%% 2. Trials (YOU write this block) ----------------------------------------------------------
% Single-precision GF solves trip MATLAB's near-singular warning (rcond ~1e-7, mostly parameter
% scaling: A ~1e3 DN vs centre/width ~1 px). Silenced during the loop only
wState = warning('off', 'MATLAB:nearlySingularMatrix');
for ks = todo
    k = subset(ks);
    fSet = fullfile(setDir, sprintf('setting_%03d.mat', k));
    if isfile(fSet), continue; end
    st = settings(k);
    q = mergeMissing(st.p, p0);
    rng(p0.sim.test_seed + k);
    xTrue = NaN(nTrials, 1);
    yTrue = NaN(nTrials, 1);
    X = NaN(nTrials, nMall, nA);
    Y = NaN(nTrials, nMall, nA);
    ST = NaN(nTrials, nMall, nA);
    AUX = NaN(nTrials, nMall, nA);

    for t = 1:nTrials
        [imgDN, xTrue(t), yTrue(t)] = makeScenarioImg(q, st);
        for a = 1:nA
            qa = arms(a).apply(q);
            roi = castRoi(imgDN, arms(a), qa);
            for m = arms(a).methods
                [X(t,m,a), Y(t,m,a), ST(t,m,a), AUX(t,m,a)] = ...
                    runMethod(allMethods{m}, roi, qa);
            end
        end
    end

    d = struct('xTrue', xTrue, 'yTrue', yTrue, 'X', X, 'Y', Y, ...
               'ST', ST, 'AUX', AUX);
    save(fSet, 'd', 'st', 'k');
    fprintf('  setting %3d (%2d/%d) %-20s done\n', k, ks, nSet, st.label);
end
warning(wState);

%% 2b. Fixed point (optional, YOURS: M4) ------------------------------------------------------
if doFixed
    fixedArms = find(strcmp({arms.prec}, 'fixed'));
    if isempty(fixedArms)
        warning('precision:noFixedArms', 'doFixed is true, but no fixed-point arms were configured.');
    else
        fprintf('\nFixed-point results:\n');
        for a = fixedArms
            for m = arms(a).methods
                nFail = 0;
                nTotal = 0;
                for ks = todo
                    k = subset(ks);
                    L = load(fullfile(setDir, sprintf('setting_%03d.mat', k)), 'd');
                    stA = L.d.ST(:, m, a);
                    nFail = nFail + nnz(stA ~= 0);
                    nTotal = nTotal + numel(stA);
                end
                fprintf('  %-20s %-15s failure rate: %.3g\n', ...
                    arms(a).name, allMethods{m}, nFail / max(nTotal, 1));
            end
        end
    end
end

%% 3. Metrics (written by Claude) -------------------------------------------------------------
Nw = p0.sensor.roi_size_px;
inWin = @(x, y) x >= 0.5 & x <= Nw + 0.5 & y >= 0.5 & y <= Nw + 0.5;
R = {};
stage6Match = NaN(nSet, 1);
for ks = todo
    k = subset(ks);
    L = load(fullfile(setDir, sprintf('setting_%03d.mat', k)), 'd', 'st');
    d = L.d;  st = L.st;  n = numel(d.xTrue);

    f6 = fullfile('results', 'sweep', 'settings', sprintf('setting_%03d.mat', k));
    if isfile(f6)
        s6 = load(f6, 'd');  n6 = min(n, size(s6.d.xEst, 1));
        stage6Match(ks) = isequaln(d.X(1:n6, 1:4, 1), s6.d.xEst(1:n6, :)) && ...
                          isequaln(d.Y(1:n6, 1:4, 1), s6.d.yEst(1:n6, :));
    end
    shape = st.p.psf.modelRule;
    if strcmp(shape, 'moffat'), shape = sprintf('moffat beta %.1f', st.p.psf.moffat_beta); end
    for a = 1:nA
        r = find(strcmp(armNames, arms(a).ref), 1);
        for m = arms(a).methods
            x = d.X(:, m, a);  y = d.Y(:, m, a);  stA = d.ST(:, m, a);
            xr = d.X(:, m, r); yr = d.Y(:, m, r); stR = d.ST(:, m, r);
            e  = accStats(x, y, d.xTrue, d.yTrue, inWin);
            er = accStats(xr, yr, d.xTrue, d.yTrue, inWin);
            both = stA == 0 & stR == 0 & isfinite(x) & isfinite(xr);
            dn = sort(hypot(x(both) - xr(both), y(both) - yr(both)));
            if isempty(dn), dn = NaN; end
            R{end + 1} = struct('k', k, 'label', st.label, 'scenario', st.scenario, ...
                'sigma', st.p.psf.sigma_px, 'S', st.p.star.signal_e, 'k_bg', st.k_bg, 'shape', shape, ...
                'arm', arms(a).name, 'prec', arms(a).prec, 'tol', arms(a).tol, ...
                'coord', arms(a).coord, 'solve', arms(a).solve, 'method', allMethods{m}, ...
                'rms', e.rmsRadial, 'medianE', e.medianE, 'p95E', e.p95E, 'failRate', e.failRate, ...
                'refArm', arms(a).ref, 'refRms', er.rmsRadial, 'refFail', er.failRate, ...
                'numMed', median(dn), 'numP99', dn(max(1, ceil(0.99 * numel(dn)))), 'numMax', dn(end), ...
                'numRatio', dn(max(1, ceil(0.99 * numel(dn)))) / er.rmsRadial, ...
                'newFail', mean(stR == 0 & stA ~= 0), 'newOk', mean(stR ~= 0 & stA == 0), ...
                'auxMean', mean(d.AUX(:, m, a), 'omitnan'), 'auxRefMean', mean(d.AUX(:, m, r), 'omitnan'), ...
                'auxFlip', mean(d.AUX(:, m, a) ~= d.AUX(:, m, r) & isfinite(d.AUX(:, m, r))), ...
                'stat4', mean(stA == 4));
        end
    end
end
P = struct2table([R{:}]);
writetable(P, fullfile(outDir, 'T7_precision.csv'));
ok6 = stage6Match(todo);
fprintf('\nDouble arm reproduces Stage 6 on %d of %d settings (%d without a Stage 6 file).\n', ...
        nnz(ok6 == 1), numel(ok6), nnz(isnan(ok6)));
if any(ok6 == 0), warning('precision:stage6', 'Double arm differs from Stage 6 - check seeds / params before using the results.'); end

% Q1/Q2 summary: single vs double, per method, worst over the subset
for sArm = {'single', 'single tuned'}
    fprintf('\nSingle vs double (arm ''%s''), worst setting per method:\n', sArm{1});
    fprintf('%-15s %11s %11s %9s %9s %9s %11s\n', 'method', 'numP99 px', 'numMax px', 'numRatio', 'newFail', 'newOk', 'aux d->s');
    for m = arms(2).methods
        q = strcmp(P.arm, sArm{1}) & strcmp(P.method, allMethods{m});
        fprintf('%-15s %11.2e %11.2e %9.1e %9.4f %9.4f %5.2f->%-5.2f\n', allMethods{m}, max(P.numP99(q)), ...
                max(P.numMax(q)), max(P.numRatio(q)), max(P.newFail(q)), max(P.newOk(q)), ...
                mean(P.auxRefMean(q), 'omitnan'), mean(P.auxMean(q), 'omitnan'));
    end
end
fprintf('(aux: fast_gf nPixels, gauss_fit_std iterations, sup = first choice + 10*fallback)\n');

% Q3 table: Fast GF pivot tolerance (centred, normal). DECISION (yours): pick the tol.
isTolRow = strcmp(P.method, 'fast_gf') & strcmp(P.coord, 'centred') & strcmp(P.solve, 'normal') & ...
           ~strcmp(P.arm, 'single tuned');
fprintf('\nFast GF pivot tolerance (all settings; vs the double 1e-8 baseline):\n');
fprintf('%-7s %-9s %9s %9s %9s %11s %11s\n', 'prec', 'tol', 'failRate', 'newFail', 'newOk', 'rms nom', 'numP99 max');
for pr = {'double', 'single'}
    for tolV = pivotTols
        q = isTolRow & strcmp(P.prec, pr{1}) & abs(P.tol - tolV) <= 1e-3 * tolV;
        if ~any(q), continue; end
        qn = q & strcmp(P.scenario, 'nominal');
        fprintf('%-7s %-9.0e %9.4f %9.4f %9.4f %11.4f %11.2e\n', pr{1}, tolV, mean(P.failRate(q)), ...
                mean(P.newFail(q)), mean(P.newOk(q)), mean(P.rms(qn), 'omitnan'), max(P.numP99(q)));
    end
end
% Select the tolerance minimizing singular systems slipping through, then false rejects.
qBase = strcmp(P.prec, 'single') & strcmp(P.method, 'fast_gf') & ...
        strcmp(P.coord, 'centred') & strcmp(P.solve, 'normal');
scores = NaN(numel(pivotTols), 3);
for it = 1:numel(pivotTols)
    q = qBase & abs(P.tol - pivotTols(it)) <= 1e-3 * pivotTols(it);
    if any(q)
        scores(it,:) = [max(P.newOk(q), [], 'omitnan'), ...
                        max(P.newFail(q), [], 'omitnan'), pivotTols(it)];
    end
end
[~, ord] = sortrows(scores, [1 2 3]);
chosenTol = pivotTols(ord(1));
% (chosenTol is saved below; set p.centroid.fgfPivotTol in params_baseline yourself after checking it)
fprintf('\nChosen single fast-GF pivot tolerance: %.0e (minimizes newOk, then newFail).\n', chosenTol);

%% 4. Cost: does single fit the budget? (written by Claude; board check = TODO) ---------------
mc = p0.proc.methodCycles;
qS = p0;  qS.proc.cyclesPerOp = p0.proc.cyclesPerOpSingle;
ratio = @(meth, info) opCycles(meth, Nw, info, qS) / opCycles(meth, Nw, info, p0);
dRatio = @(meth, i0, i1) (opCycles(meth, Nw, i1, qS) - opCycles(meth, Nw, i0, qS)) / ...
                         (opCycles(meth, Nw, i1, p0) - opCycles(meth, Nw, i0, p0));
rCG  = ratio('cg', struct());
rWCG = ratio('wcg', struct());
mcS = mc;
mcS.cg  = mc.cg  * rCG;
mcS.wcg = mc.wcg * rWCG;
mcS.fast_gf.fixed     = mc.fast_gf.fixed * ratio('fast_gf', struct('nPixels', 0));
mcS.fast_gf.perPixel  = mc.fast_gf.perPixel * dRatio('fast_gf', struct('nPixels', 12), struct('nPixels', 13));
mcS.gauss_fit_std.fixed   = mc.gauss_fit_std.fixed * ratio('gauss_fit_std', struct('iterations', 0));
mcS.gauss_fit_std.perIter = mc.gauss_fit_std.perIter * dRatio('gauss_fit_std', struct('iterations', 6), struct('iterations', 7));
mcS.supervisor.overheadFastGF = mc.supervisor.overheadFastGF * rWCG;
mcS.supervisor.overheadWCG    = mc.supervisor.overheadWCG * rWCG;
fprintf('\nOp-count ratio single/double: cg %.2f, wcg %.2f, FGF fixed %.2f / per px %.2f, GF fixed %.2f / per iter %.2f\n', ...
        rCG, rWCG, mcS.fast_gf.fixed / mc.fast_gf.fixed, mcS.fast_gf.perPixel / mc.fast_gf.perPixel, ...
        mcS.gauss_fit_std.fixed / mc.gauss_fit_std.fixed, mcS.gauss_fit_std.perIter / mc.gauss_fit_std.perIter);

costD = NaN(nSet, numel(rates));  costS = NaN(nSet, numel(rates));  costT = NaN(nSet, numel(rates));  cost6 = NaN(nSet, numel(rates));
if doSup
    for ks = todo
        k = subset(ks);
        L = load(fullfile(setDir, sprintf('setting_%03d.mat', k)), 'd');
        for r = 1:numel(rates)
            m = iSup(r);
            costD(ks, r) = mean(costPerTrial(L.d.AUX(:, m, 1), L.d.AUX(:, 3, 1), L.d.AUX(:, 4, 1), mc), 'omitnan');
            costS(ks, r) = mean(costPerTrial(L.d.AUX(:, m, 2), L.d.AUX(:, 3, 2), L.d.AUX(:, 4, 2), mcS), 'omitnan');
            costT(ks, r) = mean(costPerTrial(L.d.AUX(:, m, iTuned), L.d.AUX(:, 3, iTuned), L.d.AUX(:, 4, iTuned), mcS), 'omitnan');
            cost6(ks, r) = S6.costs(k, r);
        end
    end
    budgets = S6.budgets;
    fprintf('\nSupervisor cost per star on this subset (equal weights), cycles:\n');
    fprintf('%6s %14s %12s %14s %14s %10s %7s %7s %7s\n', 'rate', 'Stage 6 (dbl)', 'double', ...
            'single (pred)', 'tuned (pred)', 'budget', 'dbl %', 'sgl %', 'tun %');
    for r = 1:numel(rates)
        fprintf('%4d Hz %14.0f %12.0f %14.0f %14.0f %10.0f %6.0f%% %6.0f%% %6.0f%%\n', rates(r), ...
                mean(cost6(todo, r)), mean(costD(todo, r)), mean(costS(todo, r)), mean(costT(todo, r)), ...
                budgets(r), 100 * mean(costD(todo, r)) / budgets(r), 100 * mean(costS(todo, r)) / budgets(r), ...
                100 * mean(costT(todo, r)) / budgets(r));
    end
    fprintf(['(Stage 6 column uses all %d Stage 6 trials, this run %d -> small differences are sampling.\n' ...
             ' Subset != all 189 settings: the 126%% full-sweep figure needs the single arm on all settings.)\n'], ...
            S6.nTrials, nTrials);
end

%% 5. Figures (written by Claude; untested in MATLAB - tell me what breaks) -------------------
mNames4 = baseNames;  col = lines(4);
nomS = strcmp(P.scenario, 'nominal');

% F7a: numeric error (single - double, p99) vs noise error (double RMS), nominal, per sigma
sigmas = unique(P.sigma(nomS)).';
f = figure('Color', 'w', 'Position', [100 100 1300 430]);
tl = tiledlayout(1, numel(sigmas), 'TileSpacing', 'compact');
for sg = sigmas
    nexttile; hold on; grid on;
    for m = 1:4
        q = nomS & strcmp(P.arm, 'single') & strcmp(P.method, mNames4{m}) & P.sigma == sg;
        [xs, o] = sort(P.S(q));  yN = P.numP99(q);  yR = P.refRms(q);
        plot(xs, yN(o), '-o', 'Color', col(m, :), 'DisplayName', [mNames4{m} ' |s-d| p99']);
        plot(xs, yR(o), '--', 'Color', col(m, :), 'DisplayName', [mNames4{m} ' RMS vs truth']);
    end
    yline(double(eps(single(4))), ':k', 'eps(single(4))', 'HandleVisibility', 'off');
    set(gca, 'XScale', 'log', 'YScale', 'log');
    xlabel('Signal S (e^-)');  ylabel('px');  title(sprintf('\\sigma = %.1f px', sg));
end
lg = legend('Orientation', 'horizontal', 'NumColumns', 4, 'Interpreter', 'none');  lg.Layout.Tile = 'south';
title(tl, 'Single precision: numeric error (solid) vs noise error (dashed)');
exportgraphics(f, fullfile(figDir, 'F7a_numeric_vs_noise.png'), 'Resolution', 300);

% F7b: Fast GF pivot tolerance sweep (nominal settings), single and double
f = figure('Color', 'w', 'Position', [100 100 1300 420]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
groups = {P.S <= 2000, 'faint (S <= 2k)'; P.S >= 5000, 'bright (S >= 5k)'};
for g = 1:2
    nexttile; hold on; grid on;
    for pr = {'double', 'single'}
        yv = arrayfun(@(tv) mean(P.failRate(isTolRow & nomS & groups{g, 1} & strcmp(P.prec, pr{1}) & ...
                                 abs(P.tol - tv) <= 1e-3 * tv)), pivotTols);
        plot(pivotTols, yv, '-o', 'DisplayName', pr{1});
    end
    xline(double(eps('single')), ':k', 'eps(single)', 'HandleVisibility', 'off');
    set(gca, 'XScale', 'log');  xlabel('fgfPivotTol');  ylabel('Fast GF failure rate');
    title(groups{g, 2});  legend('Location', 'northwest');
end
nexttile; hold on; grid on;
yOk = arrayfun(@(tv) mean(P.newOk(isTolRow & strcmp(P.prec, 'single') & abs(P.tol - tv) <= 1e-3 * tv)), pivotTols);
yFs = arrayfun(@(tv) mean(P.newFail(isTolRow & strcmp(P.prec, 'single') & abs(P.tol - tv) <= 1e-3 * tv)), pivotTols);
yFd = arrayfun(@(tv) mean(P.newFail(isTolRow & strcmp(P.prec, 'double') & abs(P.tol - tv) <= 1e-3 * tv)), pivotTols);
plot(pivotTols, yOk, '-o', 'DisplayName', 'single: accepted, double rejected');
plot(pivotTols, yFs, '-s', 'DisplayName', 'single: rejected, double accepted');
plot(pivotTols, yFd, '--^', 'DisplayName', 'double: rejected vs 1e-8');
set(gca, 'XScale', 'log');  xlabel('fgfPivotTol');  ylabel('fraction of trials');
title('Flips vs the double 1e-8 baseline');  legend('Location', 'best');
title(tl, 'Fast GF pivot tolerance in single vs double');
exportgraphics(f, fullfile(figDir, 'F7b_pivot_tolerance.png'), 'Resolution', 300);

% F7c: centred vs raw coordinates (and 'qr'), single, nominal - numeric error p99 per sigma
cmpArms = intersect({'single', 'single raw', 'single qr'}, armNames, 'stable');
if numel(cmpArms) > 1
    f = figure('Color', 'w', 'Position', [100 100 1100 420]);
    tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
    yN = NaN(numel(sigmas), numel(cmpArms));  yF = yN;
    for a = 1:numel(cmpArms)
        for s = 1:numel(sigmas)
            q = nomS & strcmp(P.method, 'fast_gf') & strcmp(P.arm, cmpArms{a}) & P.sigma == sigmas(s);
            yN(s, a) = max(P.numP99(q));  yF(s, a) = mean(P.failRate(q));
        end
    end
    nexttile; bar(1:numel(sigmas), yN); grid on; set(gca, 'YScale', 'log', 'XTickLabel', compose('%.1f', sigmas));
    xlabel('\sigma (px)'); ylabel('max over S of |single - double| p99 (px)'); legend(cmpArms, 'Location', 'northwest');
    nexttile; bar(1:numel(sigmas), yF); grid on; set(gca, 'XTickLabel', compose('%.1f', sigmas));
    xlabel('\sigma (px)'); ylabel('mean failure rate'); legend(cmpArms, 'Location', 'northwest');
    title(tl, 'Fast GF in single: centred normal equations vs raw coordinates vs QR (as written)');
    exportgraphics(f, fullfile(figDir, 'F7c_centred_vs_raw.png'), 'Resolution', 300);
end

% F7d: GF iterations (double vs single) and predicted supervisor cost per rate
f = figure('Color', 'w', 'Position', [100 100 1100 420]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; hold on; grid on;
q  = nomS & strcmp(P.arm, 'single') & strcmp(P.method, 'gauss_fit_std');
qT = nomS & strcmp(P.arm, 'single tuned') & strcmp(P.method, 'gauss_fit_std');
scatter(P.auxRefMean(q), P.auxMean(q), 30, P.sigma(q), 'filled', 'DisplayName', 'single, gf\_tol 1e-6');
scatter(P.auxRefMean(qT), P.auxMean(qT), 40, P.sigma(qT), 's', 'LineWidth', 1.2, 'DisplayName', 'single tuned, gf\_tol 1e-4');
lim = [0, max([P.auxRefMean(q); P.auxMean(q); P.auxMean(qT)]) * 1.1];
plot(lim, lim, 'k--', 'DisplayName', 'y = x');  legend('Location', 'northwest');
cb = colorbar;  cb.Label.String = '\sigma (px)';
xlabel('mean GF iterations, double');  ylabel('mean GF iterations, single');
title('GF iterations per setting (nominal)');
if doSup
    nexttile; hold on; grid on;
    bar(1:numel(rates), [mean(costD(todo, :), 1); mean(costS(todo, :), 1); mean(costT(todo, :), 1)]', 'grouped');
    plot(1:numel(rates), S6.budgets, 'k_', 'MarkerSize', 40, 'LineWidth', 2);
    set(gca, 'XTick', 1:numel(rates), 'XTickLabel', compose('%d Hz', rates), 'YScale', 'log');
    ylabel('cycles per star (subset mean)');
    legend({'double (measured costs)', 'single (PREDICTED)', 'single tuned (PREDICTED)', 'budget'}, 'Location', 'northeast');
    title('Supervisor cost: double vs single');
end
exportgraphics(f, fullfile(figDir, 'F7d_iterations_cost.png'), 'Resolution', 300);

%% 6. Save --------------------------------------------------------------------------------------
armsSaved = rmfield(arms, 'apply');
save(fullfile(outDir, 'precision_study.mat'), 'P', 'armsSaved', 'subset', 'todo', 'nTrials', ...
     'allMethods', 'rates', 'mcS', 'costD', 'costS', 'stage6Match', 'chosenTol', 'costT', 'iTuned');
fprintf('Saved results/precision/precision_study.mat, T7_precision.csv and figures/F7*.png\n');

%% ===== Local functions (written by Claude) =====================================================
function a = mk(name, prec, methods, apply, ref, tol, coord, solve, fx)
a = struct('name', name, 'prec', prec, 'methods', methods, 'apply', apply, 'ref', ref, ...
           'tol', tol, 'coord', coord, 'solve', solve, 'fx', fx);
end

function q = mergeMissing(q, p0)
f = fieldnames(p0);
for i = 1:numel(f)
    if ~isfield(q, f{i})
        q.(f{i}) = p0.(f{i});
    elseif isstruct(p0.(f{i})) && isscalar(p0.(f{i})) && isstruct(q.(f{i}))
        q.(f{i}) = mergeMissing(q.(f{i}), p0.(f{i}));
    end
end
end

function [imgDN, xT, yT] = makeScenarioImg(q, st)
s0 = params_sweeps();
N = q.sensor.roi_size_px;  c = (N + 1)/2;
xT = c + rand - 0.5;  yT = c + rand - 0.5;
if strcmp(st.posRule, 'edge')
    xT = xT + s0.fault.edge_offset_px;
end
imgE = generate_spot(q, xT, yT);
if strcmp(st.fault, 'hot')
    mask = true(N);  mask(c-1:c+1, c-1:c+1) = false;
    idx = find(mask);
    hit = idx(randi(numel(idx)));
    imgE(hit) = imgE(hit) + s0.fault.hot_pixel_e;
end
imgDN = apply_noise_chain(imgE, q);
end

function roi = castRoi(imgDN, arm, q)
switch arm.prec
    case 'double'
        roi = subtract_background(double(imgDN), q);
    case 'single'
        roi = subtract_background(single(imgDN), q);
    case 'fixed'
        roi = fi(subtract_background(double(imgDN), q), 1, arm.fx(1), arm.fx(2));
    otherwise
        error('precision:prec', 'Unknown precision "%s".', arm.prec);
end
end

function [x, y, st, aux, cls] = runMethod(name, roi, q)
aux = NaN;
switch name
    case 'cg',            [x, y, st] = cg(roi, q);
    case 'wcg',           [x, y, st] = wcg(roi, q);
    case 'fast_gf',       [x, y, st, i] = fast_gf(roi, q);        aux = i.nPixels;
    case 'gauss_fit_std', [x, y, st, i] = gauss_fit_std(roi, q);  aux = i.iterations;
    otherwise
        rate = sscanf(name, 'sup@%d');
        [x, y, st, i] = supervisor(roi, supervisor_for_rate(q, rate));
        first = i.methodId;
        if i.fallback
            first = find(strcmp({'cg', 'wcg', 'fast_gf', 'gauss_fit_std'}, i.firstChoice), 1);
        end
        aux = first + 10 * i.fallback;
end
cls = class(x);
x = double(x);  y = double(y);  st = double(st);  aux = double(aux);
end

function e = accStats(x, y, xT, yT, inWin)
bad = ~inWin(x, y);
x(bad) = NaN;  y(bad) = NaN;
e = error_summary(x, y, xT, yT);
end

function c = opCycles(meth, N, info, p)
[~, c] = op_counts(meth, N, info, p);
end

function c = costPerTrial(auxSup, nPix, iter, mc)
first = mod(auxSup, 10);  fb = auxSup >= 10;
c = mc.supervisor.overheadWCG * ones(size(auxSup));
c(first == 3) = mc.supervisor.overheadFastGF;
c(first == 2) = c(first == 2) + mc.wcg;
c(first == 3) = c(first == 3) + mc.fast_gf.fixed + mc.fast_gf.perPixel * nPix(first == 3);
c(first == 4) = c(first == 4) + mc.gauss_fit_std.fixed + mc.gauss_fit_std.perIter * iter(first == 4);
c(fb) = c(fb) + mc.wcg;
c(isnan(auxSup)) = NaN;
end
