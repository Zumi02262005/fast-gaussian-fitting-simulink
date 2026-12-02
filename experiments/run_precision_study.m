% RUN_PRECISION_STUDY  Stage 7: numeric precision of CG, WCG, Fast GF, GF and the supervisor
% in SINGLE (and optionally fixed point) vs DOUBLE, on a subset of the Stage 6 settings,
% same TEST seed, same ROIs.
% SCAFFOLD (Claude, 2026-12-02). Claude wrote the plumbing (setting subset, arms, casting,
% method runner, smoke test, metrics, cost prediction, figures); YOU write section 2 (trial
% loop) and the method changes M1-M3 below. The original (empty) file is kept as
% run_precision_study.m.bak.
%
% Questions (proposal objective 4):
%   Q1  Is single accurate enough? Per-trial numeric error |single - double| on the SAME ROI,
%       compared with the noise-driven error (RMS vs truth). numRatio = numP99 / RMS;
%       numRatio < 0.01 -> precision is not the limiting factor.
%   Q2  Does single change robustness? Status flips (double OK -> single fail = newFail,
%       double fail -> single OK = newOk), GF iterations / status 4, supervisor route flips.
%   Q3  Fast GF pivot tolerance: fgfPivotTol = 1e-8 is below single resolution
%       (eps('single') ~1.2e-7). Sweep it in single AND double (arms 'single tol ...').
%   Q4  Centred vs raw coordinates in the Fast GF normal equations (conditioning).
%   Q5  What does single buy on the board? Predicted cycles (op_counts with cyclesPerOpSingle)
%       -> per-rate supervisor cost vs budget. Does single remove the 1 Hz overrun (126%)?
%   (opt) Fixed point for CG / WCG (Fixed-Point Designer), Q formats from params_sweeps.
%
% Casting rule: the ADC output is integer DN (10 bit), exactly representable in single. The
% cast happens at the ADC output, BEFORE subtract_background, so the whole chain runs in the
% tested format, as it would on the board. makeScenarioImg draws random numbers in the same
% order as Stage 6's makeScenarioRoi -> the 'double' arm must reproduce Stage 6 bit for bit
% (section 3 checks it against results/sweep/settings/).
%
% BEFORE RUNNING - method changes (YOURS, per the AI policy; one or two lines each):
%   M1  gauss_fit_std.m: `roi = double(roi);` forces double, so GF never runs in single.
%       Keep the input class instead. The smoke test (section 1b) prints the output class of
%       every method and warns while a 'single' arm still returns double.
%   M2  gauss_fit_std.m: `rcond(dampedH) < 1e-12` and `1e-12 * max(cost, eps)` are sized for
%       double. Your call: keep them (and report what happens) or make them class-aware,
%       e.g. via eps(class(roi)). Note gf_tol_px = 1e-6 is only ~2 ulp of a single at x ~ 4
%       (eps(single(4)) = 4.8e-7).
%   M3  fast_gf.m + params_baseline.m: add p.centroid.fgfCoordRule = 'centred' | 'raw';
%       'raw' sets c = 0 before calling fgfFitNormal (the 'qr' path is raw already).
%       Needed for Q4 only; the raw arms are skipped while the field doesn't exist.
%   cg, wcg, fast_gf, estimate_snr_roi and check_saturation already follow the input class
%   (meshgrid X is double; single .* double -> single). The smoke test confirms it.
%
% PREDICTIONS (Claude, stated BEFORE the run). Source: Python float32 vs float64 simulation of
% the Fast GF FIRST fit (box3), 1,500 ROIs per point, approximate noise model (shot + 1,421 e-^2
% floor, 13.18 e-/DN, 10 bit). Approximate - your MATLAB run decides.
%   P1  Centred Fast GF: |single - double| median ~2-9e-7 px, p99 ~1e-6..3e-5 px -> about
%       3-4 orders of magnitude below the noise error (0.01-0.3 px). Single costs nothing here.
%   P2  Raw coordinates: the min Cholesky pivot ratio drops 2-3 orders (median ~5e-5..4e-4
%       vs ~0.06-0.3 centred); single error grows to p99 ~1e-3 px at sigma 0.5, S 25k
%       (~10% of the 0.0098 px RMS) and ~3e-5 px at sigma 0.7, S 5k. Centring matters in
%       single; in double it makes no visible difference.
%   P3  Pivot tolerance: valid centred fits had pivot ratio >= ~6e-3, so any tol up to 1e-3
%       should reject nothing extra (double or single). At 1e-8, numerically singular single
%       fits can slip through (expect newOk > 0 and some wild estimates at S 1k). Expected
%       choice ~1e-4 - your decision from the table in section 3. A tol >= ~1e-5 would reject
%       most RAW fits (P2), so the tol and the coordinate rule go together.
%   P4  CG / WCG: numeric error ~1e-6 px or less, no status flips.
%   P5  GF: same converged answer to ~1e-5 px; mean iterations +0..2; a few % may end in
%       status 4 because of M2. LEAST certain prediction.
%   P6  Cost: op-count ratio single/double ~0.61 per GF iteration (exp 96 vs 131, mul 3 vs 7,
%       div 18 vs 32) -> 1 Hz Design B from ~126% to roughly 80% of budget, IF the board shows
%       the same ratio. Arithmetic-only model (it missed cg by -44% before the pass term),
%       so a single-precision board build must confirm (section 4 TODO).

p0 = params_baseline();
s0 = params_sweeps();
nTrials    = 2000;       % per setting; numeric error is per ROI, 2,000 is plenty. 200 to debug.
doSup      = true;       % supervisor at 1 / 5 / 10 Hz in the 'double' and 'single' arms
doQR       = true;       % Fast GF 'qr' (as written by Wan: raw coords, rank + backslash)
doFixed    = false;      % fixed-point arms for CG / WCG (Fixed-Point Designer)
pivotTols  = [1e-8 1e-6 1e-5 1e-4 1e-3 1e-2];   % Q3 sweep (1e-8 = current baseline)
onlySubset = [];         % [] = whole subset; or positions in the subset, for debugging
outDir = fullfile('results', 'precision');
setDir = fullfile(outDir, 'settings');  figDir = fullfile(outDir, 'figures');
if ~isfolder(setDir), mkdir(setDir); end
if ~isfolder(figDir), mkdir(figDir); end

rates = s0.timing.update_rate_Hz;                                     % [1 5 10]
baseNames  = {'cg', 'wcg', 'fast_gf', 'gauss_fit_std'};
allMethods = [baseNames, cellstr(compose('sup@%d', rates))];          % columns of X, Y, ST, AUX
iSup = 4 + (1:numel(rates));
nMall = numel(allMethods);

%% 1. Setting subset and arms (written by Claude) ---------------------------------------------
% Settings come from the Stage 6 file, so labels, params and seeds are identical.
S6 = load(fullfile('results', 'sweep', 'accuracy_sweep.mat'), 'settings', 'costs', 'budgets', 'nTrials');
settings = S6.settings;
labels = {settings.label};
extraLabels = {'moffat1.5 s0.7 S5k', 'moffat1.5 s0.7 S25k', ...     % heavy wings
               'bg k2.5 s0.7 S2k', 'bg k2.5 s0.7 S10k', ...         % raised background
               'sat s0.7 S50k'};                                     % saturation
subset = find(strcmp({settings.scenario}, 'nominal'));               % all 24 nominal
for j = 1:numel(extraLabels)
    k = find(strcmp(labels, extraLabels{j}), 1);
    if isempty(k), error('precision:label', 'Setting "%s" not in accuracy_sweep.mat.', extraLabels{j}); end
    subset(end + 1) = k; %#ok<AGROW>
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
for tolV = pivotTols(pivotTols ~= baseTol)                            % Q3 (Fast GF only)
    for pr = {'double', 'single'}
        arms(end + 1) = mk(sprintf('%s tol %.0e', pr{1}, tolV), pr{1}, 3, ...
            @(q) setfield(q, 'centroid', 'fgfPivotTol', tolV), 'double', tolV, 'centred', 'normal', []); %#ok<SFLD,AGROW>
    end
end
if hasRaw                                                             % Q4
    arms(end + 1) = mk('double raw', 'double', 3, @(q) setfield(q, 'centroid', 'fgfCoordRule', 'raw'), ...
                       'double', baseTol, 'raw', 'normal', []); %#ok<SFLD>
    arms(end + 1) = mk('single raw', 'single', 3, @(q) setfield(q, 'centroid', 'fgfCoordRule', 'raw'), ...
                       'double raw', baseTol, 'raw', 'normal', []); %#ok<SFLD>
else
    fprintf('No p.centroid.fgfCoordRule yet (M3) -> raw-coordinate arms skipped.\n');
end
if doQR
    arms(end + 1) = mk('double qr', 'double', 3, @(q) setfield(q, 'centroid', 'fgfSolveRule', 'qr'), ...
                       'double', NaN, 'raw', 'qr', []); %#ok<SFLD>
    arms(end + 1) = mk('single qr', 'single', 3, @(q) setfield(q, 'centroid', 'fgfSolveRule', 'qr'), ...
                       'double qr', NaN, 'raw', 'qr', []); %#ok<SFLD>
end
if doFixed
    if ~license('test', 'Fixed_Point_Toolbox')
        error('precision:noFixed', 'Fixed-Point Designer licence not available; set doFixed = false.');
    end
    for qq = 1:size(s0.precision.fixed_point_Q, 1)
        wl = s0.precision.fixed_point_Q(qq, 1);  fl = s0.precision.fixed_point_Q(qq, 2);
        arms(end + 1) = mk(sprintf('fixed Q%d.%d', wl, fl), 'fixed', 1:2, @(q) q, ...
                           'double', NaN, 'centred', 'normal', [wl fl]); %#ok<AGROW>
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
for ks = todo
    k = subset(ks);                                     % Stage 6 index -> same seed, same ROIs
    fSet = fullfile(setDir, sprintf('setting_%03d.mat', k));
    if isfile(fSet), continue; end                      % resume: already done
    st = settings(k);
    q = mergeMissing(st.p, p0);                         % Stage 6 params + any new fields (M3)
    rng(p0.sim.test_seed + k);                          % TEST seed, as in Stage 6
    % TODO: allocate
    %   xTrue, yTrue                  nTrials x 1
    %   X, Y, ST, AUX = NaN(nTrials, nMall, nA)    (ST = status, AUX = 4th output of runMethod)
    % TODO: for t = 1:nTrials
    %   [imgDN, xTrue(t), yTrue(t)] = makeScenarioImg(q, st);   % FIRST, nothing else draws rng
    %   for a = 1:nA
    %       qa  = arms(a).apply(q);
    %       roi = castRoi(imgDN, arms(a), qa);                    % cast at the ADC output
    %       for m = arms(a).methods
    %           [X(t,m,a), Y(t,m,a), ST(t,m,a), AUX(t,m,a)] = runMethod(allMethods{m}, roi, qa);
    %       end
    %   end
    % end
    % TODO: save (keep the names - section 3 reads them):
    %   d = struct('xTrue', xTrue, 'yTrue', yTrue, 'X', X, 'Y', Y, 'ST', ST, 'AUX', AUX);
    %   save(fSet, 'd', 'st', 'k');
    %   fprintf('  setting %3d (%2d/%d) %-20s done\n', k, ks, nSet, st.label);
end

%% 2b. Fixed point (optional, YOURS: M4) ------------------------------------------------------
% castRoi's 'fixed' branch quantises the background-subtracted ROI to fi(roi, 1, WL, FL)
% (a board that subtracts in integer DN, then scales). Things to decide/check before doFixed:
%   - Range: a 10-bit ROI needs >= 11 integer bits incl. sign. Q16.8 / Q16.12 hold only
%     +/-128 / +/-8 DN, so bright pixels SATURATE the ROI itself -> scale the ROI first
%     (e.g. roi * 2^-4) or report it as the finding params_sweeps expects.
%   - cg / wcg with fi inputs: meshgrid X is double, X .* fi -> fi (full precision growth);
%     sum() grows the word length; if '/' errors for fi, use divide(numerictype(...), a, b).
%   - Fast GF / GF in fixed point are out of scope (log/exp, 5x5 solve) - say so in the paper.

%% 3. Metrics (written by Claude) -------------------------------------------------------------
Nw = p0.sensor.roi_size_px;
inWin = @(x, y) x >= 0.5 & x <= Nw + 0.5 & y >= 0.5 & y <= Nw + 0.5;   % Stage 6 Option A rule
R = {};
stage6Match = NaN(nSet, 1);
for ks = todo
    k = subset(ks);
    L = load(fullfile(setDir, sprintf('setting_%03d.mat', k)), 'd', 'st');
    d = L.d;  st = L.st;  n = numel(d.xTrue);
    % (a) the double arm must reproduce Stage 6 (same seed, same ROIs, same code)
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
                'stat4', mean(stA == 4)); %#ok<SAGROW>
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
fprintf('\nSingle vs double (arm ''single''), worst setting per method:\n');
fprintf('%-15s %11s %11s %9s %9s %9s %11s\n', 'method', 'numP99 px', 'numMax px', 'numRatio', 'newFail', 'newOk', 'aux d->s');
for m = arms(2).methods
    q = strcmp(P.arm, 'single') & strcmp(P.method, allMethods{m});
    fprintf('%-15s %11.2e %11.2e %9.1e %9.4f %9.4f %5.2f->%-5.2f\n', allMethods{m}, max(P.numP99(q)), ...
            max(P.numMax(q)), max(P.numRatio(q)), max(P.newFail(q)), max(P.newOk(q)), ...
            mean(P.auxRefMean(q), 'omitnan'), mean(P.auxMean(q), 'omitnan'));
end
fprintf('(aux: fast_gf nPixels, gauss_fit_std iterations, sup = first choice + 10*fallback)\n');

% Q3 table: Fast GF pivot tolerance (centred, normal). DECISION (yours): pick the tol.
isTolRow = strcmp(P.method, 'fast_gf') & strcmp(P.coord, 'centred') & strcmp(P.solve, 'normal');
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
% Reading it: newOk > 0 in single = fits double rejects but single accepts (numerically singular
% systems slipping through); newFail > 0 = good fits rejected by a too-strict tol.
% TODO (yours): chosen tol = ____ ; reason: ____ ; then set p.centroid.fgfPivotTol (single build).

%% 4. Cost: does single fit the budget? (written by Claude; board check = TODO) ---------------
% Predicted single cost of each method = measured double cost x op-count ratio single/double
% (op_counts with p.proc.cyclesPerOpSingle). PREDICTION, not a measurement.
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
% ASSUMPTION: no op model for the supervisor overhead (mostly the width estimate) -> WCG's ratio.
mcS.supervisor.overheadFastGF = mc.supervisor.overheadFastGF * rWCG;
mcS.supervisor.overheadWCG    = mc.supervisor.overheadWCG * rWCG;
fprintf('\nOp-count ratio single/double: cg %.2f, wcg %.2f, FGF fixed %.2f / per px %.2f, GF fixed %.2f / per iter %.2f\n', ...
        rCG, rWCG, mcS.fast_gf.fixed / mc.fast_gf.fixed, mcS.fast_gf.perPixel / mc.fast_gf.perPixel, ...
        mcS.gauss_fit_std.fixed / mc.gauss_fit_std.fixed, mcS.gauss_fit_std.perIter / mc.gauss_fit_std.perIter);
% TODO (yours, optional but strongest evidence): build the library in single (gen_c_lib with
% single example inputs), measure cg / wcg / fast_gf / gauss_fit_std / supervisor on the board
% as in Stage 8, and replace mcS with the measured values. Then report predicted vs measured.

costD = NaN(nSet, numel(rates));  costS = NaN(nSet, numel(rates));  cost6 = NaN(nSet, numel(rates));
if doSup
    for ks = todo
        k = subset(ks);
        L = load(fullfile(setDir, sprintf('setting_%03d.mat', k)), 'd');
        for r = 1:numel(rates)
            m = iSup(r);
            costD(ks, r) = mean(costPerTrial(L.d.AUX(:, m, 1), L.d.AUX(:, 3, 1), L.d.AUX(:, 4, 1), mc), 'omitnan');
            costS(ks, r) = mean(costPerTrial(L.d.AUX(:, m, 2), L.d.AUX(:, 3, 2), L.d.AUX(:, 4, 2), mcS), 'omitnan');
            cost6(ks, r) = S6.costs(k, r);
        end
    end
    budgets = S6.budgets;
    fprintf('\nSupervisor cost per star on this subset (equal weights), cycles:\n');
    fprintf('%6s %14s %14s %14s %10s %8s %8s\n', 'rate', 'Stage 6 (dbl)', 'double', 'single (pred)', 'budget', 'dbl %', 'sgl %');
    for r = 1:numel(rates)
        fprintf('%4d Hz %14.0f %14.0f %14.0f %10.0f %7.0f%% %7.0f%%\n', rates(r), mean(cost6(todo, r)), ...
                mean(costD(todo, r)), mean(costS(todo, r)), budgets(r), ...
                100 * mean(costD(todo, r)) / budgets(r), 100 * mean(costS(todo, r)) / budgets(r));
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
q = nomS & strcmp(P.arm, 'single') & strcmp(P.method, 'gauss_fit_std');
scatter(P.auxRefMean(q), P.auxMean(q), 30, P.sigma(q), 'filled');
lim = [0, max([P.auxRefMean(q); P.auxMean(q)]) * 1.1];  plot(lim, lim, 'k--');
cb = colorbar;  cb.Label.String = '\sigma (px)';
xlabel('mean GF iterations, double');  ylabel('mean GF iterations, single');
title('GF iterations per setting (nominal)');
if doSup
    nexttile; hold on; grid on;
    bar(1:numel(rates), [mean(costD(todo, :), 1); mean(costS(todo, :), 1)]', 'grouped');
    plot(1:numel(rates), S6.budgets, 'k_', 'MarkerSize', 40, 'LineWidth', 2);
    set(gca, 'XTick', 1:numel(rates), 'XTickLabel', compose('%d Hz', rates), 'YScale', 'log');
    ylabel('cycles per star (subset mean)');
    legend({'double (measured costs)', 'single (PREDICTED costs)', 'budget'}, 'Location', 'northeast');
    title('Supervisor cost: double vs single');
end
exportgraphics(f, fullfile(figDir, 'F7d_iterations_cost.png'), 'Resolution', 300);

%% 6. Save --------------------------------------------------------------------------------------
armsSaved = rmfield(arms, 'apply');                                   % no function handles in the .mat
save(fullfile(outDir, 'precision_study.mat'), 'P', 'armsSaved', 'subset', 'todo', 'nTrials', ...
     'allMethods', 'rates', 'mcS', 'costD', 'costS', 'stage6Match');
fprintf('Saved results/precision/precision_study.mat, T7_precision.csv and figures/F7*.png\n');

%% ===== Local functions (written by Claude) =====================================================
function a = mk(name, prec, methods, apply, ref, tol, coord, solve, fx)
a = struct('name', name, 'prec', prec, 'methods', methods, 'apply', apply, 'ref', ref, ...
           'tol', tol, 'coord', coord, 'solve', solve, 'fx', fx);
end

function q = mergeMissing(q, p0)
% Add any field of p0 that the (older, Stage 6) setting params lack; existing values untouched.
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
% Same as Stage 6 makeScenarioRoi, but returns the raw ADC image (DN) so it can be cast
% before background subtraction. Random draws in the SAME order: position, (hot pixel), noise.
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
% Cast at the ADC output, then subtract the known background in that format.
switch arm.prec
    case 'double'
        roi = subtract_background(double(imgDN), q);
    case 'single'
        roi = subtract_background(single(imgDN), q);
    case 'fixed'
        % Default model: subtract in double, quantise the ROI (see section 2b). Yours to change.
        roi = fi(subtract_background(double(imgDN), q), 1, arm.fx(1), arm.fx(2));
    otherwise
        error('precision:prec', 'Unknown precision "%s".', arm.prec);
end
end

function [x, y, st, aux, cls] = runMethod(name, roi, q)
% One method on one ROI. Outputs stored as double; cls = class the method actually returned.
% aux: fast_gf nPixels | gauss_fit_std iterations | supervisor first choice + 10*fallback | NaN.
aux = NaN;
switch name
    case 'cg',            [x, y, st] = cg(roi, q);
    case 'wcg',           [x, y, st] = wcg(roi, q);
    case 'fast_gf',       [x, y, st, i] = fast_gf(roi, q);        aux = i.nPixels;
    case 'gauss_fit_std', [x, y, st, i] = gauss_fit_std(roi, q);  aux = i.iterations;
    otherwise                                                   % 'sup@<rate>'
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
% error_summary with the Stage 6 window rule (out-of-window estimate = failure).
bad = ~inWin(x, y);
x(bad) = NaN;  y(bad) = NaN;
e = error_summary(x, y, xT, yT);
end

function c = opCycles(meth, N, info, p)
[~, c] = op_counts(meth, N, info, p);
end

function c = costPerTrial(auxSup, nPix, iter, mc)
% Same cost rule as Stage 6 section 4, from the supervisor's first choice and fallback flag.
first = mod(auxSup, 10);  fb = auxSup >= 10;
c = mc.supervisor.overheadWCG * ones(size(auxSup));
c(first == 3) = mc.supervisor.overheadFastGF;
c(first == 2) = c(first == 2) + mc.wcg;
c(first == 3) = c(first == 3) + mc.fast_gf.fixed + mc.fast_gf.perPixel * nPix(first == 3);
c(first == 4) = c(first == 4) + mc.gauss_fit_std.fixed + mc.gauss_fit_std.perIter * iter(first == 4);
c(fb) = c(fb) + mc.wcg;
c(isnan(auxSup)) = NaN;
end
