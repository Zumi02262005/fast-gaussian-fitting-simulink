% RUN_ACCURACY_SWEEP  Stage 6: Monte Carlo accuracy of CG, WCG, Fast GF, GF and the
% supervisor at 1 / 5 / 10 Hz, over the proposal's four scenarios, on the TEST seed.

p0 = params_baseline();
s0 = params_sweeps();
nTrials      = 10000;
onlySettings = [];
outDir = fullfile('results', 'sweep');  setDir = fullfile(outDir, 'settings');
if ~isfolder(setDir), mkdir(setDir); end

methodNames = {'cg', 'wcg', 'fast_gf', 'gauss_fit_std'};
nM = numel(methodNames);
rates = s0.timing.update_rate_Hz;
pRate = supervisor_for_rate(p0, rates(1));
for r = 2:numel(rates), pRate(r) = supervisor_for_rate(p0, rates(r)); end
nCheck = 200;

%% 1. Setting list (written by Claude: data definition only) --------------------------------
settings = buildSettings(p0, s0);
nSet = numel(settings);
fprintf('%d settings (%s)\n', nSet, strjoin(unique({settings.scenario}, 'stable'), ', '));
todo = 1:nSet;
if ~isempty(onlySettings), todo = onlySettings; end

%% 2. Trials (YOU write this block) ----------------------------------------------------------
for k = todo
    fSet = fullfile(setDir, sprintf('setting_%03d.mat', k));
    if isfile(fSet), continue; end
    st = settings(k);
    q = st.p;
    rng(p0.sim.test_seed + k);
    
    xTrue = NaN(nTrials,1); yTrue = NaN(nTrials,1);
    xEst = NaN(nTrials,nM); yEst = NaN(nTrials,nM); ok = false(nTrials,nM);
    snrEst = NaN(nTrials,1); sigmaEst = NaN(nTrials,1); nSat = zeros(nTrials,1);
    nPixFGF = NaN(nTrials,1); iterGF = NaN(nTrials,1);
    for t = 1:nTrials
        [roi,xTrue(t),yTrue(t)] = makeScenarioRoi(q,st);
        [snrEst(t),e] = estimate_snr_roi(roi,q); sigmaEst(t) = e.sigma_px;
        [~,nSat(t)] = check_saturation(roi,q);
        [xEst(t,1),yEst(t,1),sc] = cg(roi,q); ok(t,1) = check_result(xEst(t,1),yEst(t,1),sc,struct('sigma',[NaN NaN],'nPixels',NaN),roi,q);
        [xEst(t,2),yEst(t,2),sc] = wcg(roi,q); ok(t,2) = check_result(xEst(t,2),yEst(t,2),sc,struct('sigma',[NaN NaN],'nPixels',NaN),roi,q);
        [xEst(t,3),yEst(t,3),sc,fi] = fast_gf(roi,q); nPixFGF(t)=fi.nPixels; ok(t,3)=check_result(xEst(t,3),yEst(t,3),sc,fi,roi,q);
        [xEst(t,4),yEst(t,4),sc,gi] = gauss_fit_std(roi,q); iterGF(t)=gi.iterations; ok(t,4)=check_result(xEst(t,4),yEst(t,4),sc,gi,roi,q);
    end
    d = struct('xTrue',xTrue,'yTrue',yTrue,'xEst',xEst,'yEst',yEst,'ok',ok, ...
        'snrEst',snrEst,'sigmaEst',sigmaEst,'nSat',nSat,'nPixFGF',nPixFGF,'iterGF',iterGF);
    save(fSet,'d','st');
    fprintf('  setting %3d/%d %-12s done\n', k, nSet, st.label);
end

%% 3. Supervisor per rate by replay + check against supervisor.m (written by Claude) ---------
sup = cell(nSet, numel(rates));
for k = todo
    S = load(fullfile(setDir, sprintf('setting_%03d.mat', k)), 'd', 'st');
    for r = 1:numel(rates)
        pr = pRate(r);
        lowIdx = find(strcmp(methodNames, pr.supervisor.lowSnrMethodRule));
        [x, y, used, chosen, isFb] = replay(S.d, pr.supervisor.snr_switch, ...
                                            pr.supervisor.sigma_switch_px, lowIdx);
        sup{k, r} = struct('x', x, 'y', y, 'used', used, 'chosen', chosen, 'isFb', isFb);
    end

    rng(p0.sim.test_seed + k);
    for t = 1:min(nCheck, nTrials)
        roi = makeScenarioRoi(S.st.p, S.st);
        for r = 1:numel(rates)
            q = pRate(r);  q.psf = S.st.p.psf;  q.star = S.st.p.star;  q.noise = S.st.p.noise;
            [xs, ys] = supervisor(roi, q);
            assert(isequaln([xs ys], [sup{k, r}.x(t) sup{k, r}.y(t)]), ...
                   'Replay differs from supervisor.m: setting %d, trial %d, %d Hz', k, t, rates(r));
        end
    end
end
fprintf('Replay matches supervisor.m on %d trials x %d settings x %d rates.\n', ...
        min(nCheck, nTrials), numel(todo), numel(rates));
%% 4. Metrics (user-written; fixed by Claude 2026-12-02 - see notes) --------------------------
mc = p0.proc.methodCycles;
budgets = arrayfun(@(r) pRate(r).timing.budget_cycles, 1:numel(rates));
metricRows = struct('scenario', {}, 'label', {}, 'sigma', {}, 'S', {}, 'k_bg', {}, ...
    'shape', {}, 'method', {}, 'rms', {}, 'meanE', {}, 'medianE', {}, 'p95E', {}, 'failRate', {});
costs = NaN(nSet, numel(rates));
Nw = p0.sensor.roi_size_px;
inWin = @(x, y) x >= 0.5 & x <= Nw + 0.5 & y >= 0.5 & y <= Nw + 0.5;
supLabel = @(r) sprintf('supervisor @ %d Hz (%s)', rates(r), ...
                        designName(pRate(r).supervisor.lowSnrMethodRule));
for k = todo
    S = load(fullfile(setDir, sprintf('setting_%03d.mat', k)), 'd', 'st');
    st = S.st;
    d = S.d;
    shape = st.p.psf.modelRule;
    if strcmp(shape, 'moffat')
        shape = sprintf('moffat beta %.1f', st.p.psf.moffat_beta);
    end
    row = @(scn, method, e) struct('scenario', scn, 'label', st.label, ...
        'sigma', st.p.psf.sigma_px, 'S', st.p.star.signal_e, 'k_bg', st.k_bg, ...
        'shape', shape, 'method', method, 'rms', e.rmsRadial, 'meanE', e.meanE, ...
        'medianE', e.medianE, 'p95E', e.p95E, 'failRate', e.failRate);

    % single methods: raw outputs (NaN only on status ~= 0), not filtered by check_result
    for m = 1:nM
        e = error_summary(winNaN(d.xEst(:, m), d.yEst(:, m), inWin), winNaN2(d.xEst(:, m), d.yEst(:, m), inWin), d.xTrue, d.yTrue);
        metricRows(end + 1) = row(st.scenario, methodNames{m}, e);
    end
    % supervisors: one result vector per rate (NaN when rejected = failure)
    for r = 1:numel(rates)
        sr = sup{k, r};
        e = error_summary(winNaN(sr.x, sr.y, inWin), winNaN2(sr.x, sr.y, inWin), d.xTrue, d.yTrue);
        metricRows(end + 1) = row(st.scenario, supLabel(r), e);

        % cost per star (cycles), per trial, from the board measurements
        ch = sr.chosen;
        c = mc.supervisor.overheadWCG * ones(nTrials, 1);
        c(ch == 3) = mc.supervisor.overheadFastGF;
        c(ch == 2) = c(ch == 2) + mc.wcg;
        c(ch == 3) = c(ch == 3) + mc.fast_gf.fixed + mc.fast_gf.perPixel * d.nPixFGF(ch == 3);
        c(ch == 4) = c(ch == 4) + mc.gauss_fit_std.fixed + mc.gauss_fit_std.perIter * d.iterGF(ch == 4);
        c(sr.isFb) = c(sr.isFb) + mc.wcg;
        costs(k, r) = mean(c, 'omitnan');
    end

    % saturation scenario: also the saturated trials alone (~11%)
    if strcmp(st.scenario, 'saturation')
        ix = d.nSat > 0;
        fprintf('  saturation setting: %d of %d trials saturated\n', nnz(ix), nTrials);
        for m = 1:nM
            e = error_summary(winNaN(d.xEst(ix, m), d.yEst(ix, m), inWin), winNaN2(d.xEst(ix, m), d.yEst(ix, m), inWin), d.xTrue(ix), d.yTrue(ix));
            metricRows(end + 1) = row('saturation-subset', methodNames{m}, e);
        end
        for r = 1:numel(rates)
            e = error_summary(winNaN(sup{k, r}.x(ix), sup{k, r}.y(ix), inWin), winNaN2(sup{k, r}.x(ix), sup{k, r}.y(ix), inWin), d.xTrue(ix), d.yTrue(ix));
            metricRows(end + 1) = row('saturation-subset', supLabel(r), e);
        end
    end
end
M = struct2table(metricRows);
isSup = startsWith(M.method, 'supervisor');

% Budget check per rate (equal weights over the settings run)
fprintf('\nSupervisor cost vs budget (cycles per star):\n');
for r = 1:numel(rates)
    cr = costs(todo, r);
    fprintf('  %2d Hz (%s): mean %.0f, worst setting %.0f, budget %.0f -> mean %.0f%% of budget\n', ...
            rates(r), designName(pRate(r).supervisor.lowSnrMethodRule), mean(cr, 'omitnan'), ...
            max(cr), budgets(r), 100 * mean(cr, 'omitnan') / budgets(r));
end

%% 5. Figures and tables (user-written; fixed by Claude 2026-12-02) ---------------------------
figDir = fullfile(outDir, 'figures');
if ~isfolder(figDir), mkdir(figDir); end
names7 = [methodNames, arrayfun(supLabel, 1:numel(rates), 'UniformOutput', false)];
styles = {'-o', '-s', '-^', '-d', '--x', '--+', '--*'};

% F6a: nominal RMS versus signal, per sigma
sigmas = unique(M.sigma(strcmp(M.scenario, 'nominal'))).';
f = figure('Color', 'w', 'Position', [100 100 1300 420]);
tl = tiledlayout(1, numel(sigmas), 'TileSpacing', 'compact');
for sg = sigmas
    nexttile; hold on; grid on;
    for m = 1:numel(names7)
        q = strcmp(M.scenario, 'nominal') & M.sigma == sg & strcmp(M.method, names7{m});
        [x, o] = sort(M.S(q));  y = M.rms(q);
        plot(x, y(o), styles{m}, 'DisplayName', names7{m});
    end
    set(gca, 'XScale', 'log', 'YScale', 'log');
    xlabel('Signal S (e^-)'); ylabel('RMS error (px)');
    title(sprintf('\\sigma = %.1f px', sg));
end
lg = legend('Orientation', 'horizontal', 'NumColumns', 4, 'Interpreter', 'none');  lg.Layout.Tile = 'south';
title(tl, 'Stage 6 nominal (Gaussian PSF), test seed');
exportgraphics(f, fullfile(figDir, 'F6a_nominal_rms.png'), 'Resolution', 300);

% F6b: PSF shape at sigma 0.7, S 5k and 25k (Gaussian = reference)
sgB = 0.7;
f = figure('Color', 'w', 'Position', [100 100 1100 420]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for SB = [5000 25000]
    nexttile; hold on; grid on;
    sel = ismember(M.scenario, {'nominal', 'shape'}) & M.sigma == sgB & M.S == SB;
    shapeOrder = {'gaussian', 'moffat beta 5.0', 'moffat beta 2.5', 'moffat beta 1.5', 'airy'};
    for m = 1:numel(names7)
        y = NaN(1, numel(shapeOrder));
        for h = 1:numel(shapeOrder)
            q = sel & strcmp(M.method, names7{m}) & strcmp(M.shape, shapeOrder{h});
            if any(q), y(h) = M.rms(find(q, 1)); end
        end
        plot(1:numel(shapeOrder), y, styles{m}, 'DisplayName', names7{m});
    end
    set(gca, 'XTick', 1:numel(shapeOrder), 'YScale', 'log', 'XTickLabel', ...
        {'Gaussian', 'Moffat \beta=5', 'Moffat \beta=2.5', 'Moffat \beta=1.5', 'Airy'});
    ylabel('RMS error (px)');  title(sprintf('\\sigma %.1f px, S = %d e^-', sgB, SB));
end
lg = legend('Orientation', 'horizontal', 'NumColumns', 4, 'Interpreter', 'none');  lg.Layout.Tile = 'south';
title(tl, 'PSF shape (FWHM-matched): does the Gaussian model hurt on heavy wings?');
exportgraphics(f, fullfile(figDir, 'F6b_shape_rms.png'), 'Resolution', 300);

% F6c: raised background at sigma 0.7, per S
sgC = 0.7;
bgS = unique(M.S(strcmp(M.scenario, 'background'))).';
f = figure('Color', 'w', 'Position', [100 100 1300 420]);
tl = tiledlayout(1, numel(bgS), 'TileSpacing', 'compact');
for SC = bgS
    nexttile; hold on; grid on;
    for m = 1:numel(names7)
        q = strcmp(M.scenario, 'background') & M.S == SC & M.sigma == sgC & strcmp(M.method, names7{m});
        [x, o] = sort(M.k_bg(q));  y = M.rms(q);
        plot(x, y(o), styles{m}, 'DisplayName', names7{m});
    end
    set(gca, 'YScale', 'log');
    xlabel('Background factor k'); ylabel('RMS error (px)');
    title(sprintf('\\sigma %.1f px, S = %d e^-', sgC, SC));
end
lg = legend('Orientation', 'horizontal', 'NumColumns', 4, 'Interpreter', 'none');  lg.Layout.Tile = 'south';
exportgraphics(f, fullfile(figDir, 'F6c_background_rms.png'), 'Resolution', 300);

% T6: abnormal-condition table
ab = ismember(M.scenario, {'saturation', 'saturation-subset', 'hotpixel', 'edge'});
abnormalTable = M(ab, {'scenario', 'label', 'method', 'rms', 'medianE', 'p95E', 'failRate'});
writetable(abnormalTable, fullfile(outDir, 'T6_abnormal.csv'));
writetable(M, fullfile(outDir, 'T6_all_metrics.csv'));

% F6d: supervisor cost per rate vs budget
f = figure('Color', 'w'); hold on; grid on;
meanC = mean(costs(todo, :), 1, 'omitnan');  worstC = max(costs(todo, :), [], 1);
% numeric x (categorical() sorts '10 Hz' before '5 Hz')
hb = bar(1:numel(rates), [meanC; worstC]', 'grouped');
plot(1:numel(rates), budgets, 'k_', 'MarkerSize', 40, 'LineWidth', 2);
set(gca, 'XTick', 1:numel(rates), 'XTickLabel', compose('%d Hz', rates));
set(gca, 'YScale', 'log');  ylabel('cycles per star');
legend({'mean over settings', 'worst setting', 'budget'}, 'Location', 'northeast');
title('Supervisor cost per star vs budget (board-measured costs)');
exportgraphics(f, fullfile(figDir, 'F6d_supervisor_cost.png'), 'Resolution', 300);

%% 6. Save ---------------------------
save(fullfile(outDir, 'accuracy_sweep.mat'), 'settings', 'sup', 'rates', 'methodNames', ...
     'nTrials', 'todo', 'M', 'costs', 'budgets', 'abnormalTable');
fprintf('Saved results/sweep/accuracy_sweep.mat, T6_*.csv and results/sweep/figures/F6*.png\n');

%% ===== Local functions  =====================================================
function x = winNaN(x, y, inWin)
% x with out-of-window estimates set to NaN (Option A metric rule)
x(~inWin(x, y)) = NaN;
end

function y = winNaN2(x, y, inWin)
% y with out-of-window estimates set to NaN (Option A metric rule)
y(~inWin(x, y)) = NaN;
end

function settings = buildSettings(p0, s0)
% One struct per setting: scenario, label, p (params for that setting), posRule, fault.
settings = struct('scenario', {}, 'label', {}, 'p', {}, 'posRule', {}, 'fault', {}, 'k_bg', {});
add = @(scn, lbl, q, pos, flt, kbg) struct('scenario', scn, 'label', lbl, 'p', q, ...
                                         'posRule', pos, 'fault', flt, 'k_bg', kbg);
sig0Sq = p0.noise.noise_floor_e^2;
% nominal + PSF shapes (Gaussian first = nominal)
shapes = [{'gaussian', NaN}; {'moffat', 1.5}; {'moffat', 2.5}; {'moffat', 5}; {'airy', NaN}];
for h = 1:size(shapes, 1)
    for sg = s0.psf.sigma_px
        for S = s0.snr.signal_e
            q = p0;  q.psf.modelRule = shapes{h, 1};  q.psf.sigma_px = sg;  q.star.signal_e = S;
            if ~isnan(shapes{h, 2}), q.psf.moffat_beta = shapes{h, 2}; end
            if h == 1, scn = 'nominal'; else, scn = 'shape'; end
            lbl = sprintf('%s%s s%.1f S%dk', shapes{h, 1}, betaTag(shapes{h, 2}), sg, round(S / 1000));
            settings(end + 1) = add(scn, lbl, q, 'uniform', 'none', 1);
        end
    end
end

% raised background (Gaussian): B = (k^2 - 1) * sigma_0^2  (params_sweeps)
for kb = s0.bg.k
    for sg = s0.psf.sigma_px
        for S = s0.bg.signal_e
            q = p0;  q.psf.sigma_px = sg;  q.star.signal_e = S;
            q.noise.bg_level_e = (kb^2 - 1) * sig0Sq;
            settings(end + 1) = add('background', sprintf('bg k%.1f s%.1f S%dk', kb, sg, round(S / 1000)), ...
                                    q, 'uniform', 'none', kb);
        end
    end
end

% abnormal: saturation
q = p0;  q.psf.sigma_px = s0.sat.sigma_px;  q.star.signal_e = s0.sat.signal_e;
settings(end + 1) = add('saturation', sprintf('sat s%.1f S%dk', s0.sat.sigma_px, s0.sat.signal_e / 1000), ...
                        q, s0.sat.positionRule, 'none', 1);

% abnormal: hot pixel
for sg = s0.psf.sigma_px
    for S = [2000 5000 25000]
        q = p0;  q.psf.sigma_px = sg;  q.star.signal_e = S;
        settings(end + 1) = add('hotpixel', sprintf('hot s%.1f S%dk', sg, round(S / 1000)), ...
                                q, 'uniform', 'hot', 1);
    end
end

% abnormal: edge star
for sg = s0.psf.sigma_px
    for S = [5000 25000]
        q = p0;  q.psf.sigma_px = sg;  q.star.signal_e = S;
        settings(end + 1) = add('edge', sprintf('edge s%.1f S%dk', sg, round(S / 1000)), ...
                                q, 'edge', 'none', 1); %#ok<AGROW>
    end
end
end

function t = betaTag(b)
if isnan(b), t = ''; else, t = sprintf('%.1f', b); end
end

function [roi, xT, yT] = makeScenarioRoi(q, st)

% One background-subtracted ROI for setting st. Random draws, in this order: position,
% (hot-pixel location), then the noise chain. Keep section 2 calling this FIRST per trial.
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
roi = subtract_background(apply_noise_chain(imgE, q), q);
end

function [xS, yS, used, chosen, isFb] = replay(d, snrSwitch, sigmaSwitch, lowIdx)
% Vectorised supervisor rules (same as tune_rate_budget.m / tune_supervisor.m).
% Method indices: 1 cg, 2 wcg, 3 fast_gf, 4 gauss_fit_std; chosen 0 = no signal;
% used 0 = failed; isFb = first choice failed and WCG was tried.
n = numel(d.snrEst);
chosen = 2 * ones(n, 1);
wide  = isfinite(d.sigmaEst) & d.sigmaEst > sigmaSwitch;
toFGF = d.nSat == 0 & d.snrEst >= snrSwitch & ~wide;
toLow = d.nSat == 0 & d.snrEst < snrSwitch;
chosen(toFGF) = 3;
chosen(toLow) = lowIdx;
chosen(d.snrEst <= 0) = 0;
okChosen = false(n, 1);
v = chosen > 0;
okChosen(v) = d.ok(sub2ind(size(d.ok), find(v), chosen(v)));
used = chosen .* okChosen;
isFb = v & ~okChosen & chosen ~= 2;
used(isFb & d.ok(:, 2)) = 2;
xS = NaN(n, 1);  yS = NaN(n, 1);
u = used > 0;
xS(u) = d.xEst(sub2ind(size(d.xEst), find(u), used(u)));
yS(u) = d.yEst(sub2ind(size(d.yEst), find(u), used(u)));
end

function n = designName(lowRule)
if strcmpi(lowRule, 'gauss_fit_std'), n = 'B'; else, n = 'A'; end
end
