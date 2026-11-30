% TUNE_SUPERVISOR  Choose snr_switch and sigma_switch_px on the TUNING seed (Stage 5).
%
% Run from the project root (with src/ and params/ on the path):
%   >> tune_supervisor
%
% Idea (fast): the supervisor only ever returns the result of ONE of the four
% methods (or WCG as a fallback). So run every method once per trial, store
% all their results plus the supervisor's inputs (snrEst, sigmaEst, nSat) and
% each method's check_result outcome. Then "replay" the supervisor's rules for
% every candidate threshold pair from the stored data - no re-running methods.
%
% Rules that are NOT tuned here: rule order, lowSnrMethodRule, saturation rule,
% outlierRule - they come from params_baseline. Only snr_switch and
% sigma_switch_px are searched.
%
% Seeds: everything here uses p.sim.tuning_seed. NEVER rerun this on
% p.sim.test_seed - the test seed is only for the final reported results.
%
% Needs: random true centroid in generate_spot, src/metrics, src/supervisor.
% Output: results/tuning/tune_supervisor.mat and Figures A-C.

p0 = params_baseline();
s0 = params_sweeps();

% ---- Settings ----------------------------------------------------------------
signals = s0.snr.signal_e;             % [1000 2000 5000 10000 20000 25000]
sigmas  = s0.psf.sigma_px;             % [0.5 0.7 1.0 1.5]
nTrials = 1000;                        % per setting (final sweep uses 10,000)
p0.psf.modelRule = 'gaussian';         % tune on Gaussian; final sweep tests Moffat/Airy

methodNames = {'cg', 'wcg', 'fast_gf', 'gauss_fit_std'};
nM = numel(methodNames);

% Candidate thresholds (Inf = rule never fires)
snrCandidates = [0 3 5 8 10 12 15 20 25 30 40 50 60 80 100 150];     % 0 = never "low SNR"
sigmaCandidates = [0.8 0.9 1.0 1.1 1.2 1.3 1.5 Inf];

% ---- Run options ----------------------------------------------------------------
loadSaved      = true;   % true: reuse the stored trials (skip section 1, seconds instead of hours)
savedFile      = fullfile('results', 'tuning', 'tune_supervisor.mat');
lowSnrOverride = 'gauss_fit_std';      % '' = use params_baseline; 'wcg' or 'gauss_fit_std' to compare designs
                          % (Design A = 'wcg', Design B = 'gauss_fit_std')
if ~isempty(lowSnrOverride)
    p0.supervisor.lowSnrMethodRule = lowSnrOverride;
end
designTag = p0.supervisor.lowSnrMethodRule;    % used in printouts and the results file name

% ---- DECISIONS (yours - state them in the report) ---------------------------
failLimit = 0.05;      % DECISION: a single method only counts as "best" in a setting
                       % if it fails on at most this share of trials
scoreRule = 'mean';    % DECISION: 'mean'  - mean over settings of supRMS / bestRMS (average closeness)
                       %           'max'   - worst setting's ratio                  (worst case)
                       %           'within10' - number of settings within 10% of best (more = better)
failMargin = 0.02;     % DECISION: supervisor may fail at most this much more often than
                       % the best single method in any setting, or the pair is rejected

nS = numel(signals);  nG = numel(sigmas);  nSet = nS * nG;

%% 1. Run every method once per trial (the slow part, done once) ------------
if loadSaved
    saved = load(savedFile, 'data', 'nTrials');
    data = saved.data;  nTrials = saved.nTrials;
    assert(numel(data) == nSet, 'Saved data has %d settings, expected %d.', numel(data), nSet);
    fprintf('\nLoaded %d settings x %d trials from %s (section 1 skipped).\n', nSet, nTrials, savedFile);
else
fprintf('\n==== Tuning data: %d settings x %d trials x %d methods (tuning seed %d) ====\n', ...
        nSet, nTrials, nM, p0.sim.tuning_seed);
dataCell = cell(nSet, 1);
k = 0;
for iG = 1:nG
    for iS = 1:nS
        k = k + 1;
        p = p0;  p.psf.sigma_px = sigmas(iG);  p.star.signal_e = signals(iS);
        rng(p0.sim.tuning_seed + k);           % per-setting seed: rerunnable alone

        xTrue = NaN(nTrials, 1);   yTrue = NaN(nTrials, 1);
        xEst  = NaN(nTrials, nM);  yEst  = NaN(nTrials, nM);
        ok    = false(nTrials, nM);
        snrEst = NaN(nTrials, 1);  sigmaEst = NaN(nTrials, 1);
        nSat  = zeros(nTrials, 1); iterGF = NaN(nTrials, 1);

        for t = 1:nTrials
            [imgE, xTrue(t), yTrue(t)] = generate_spot(p);          % random true centroid
            roi = subtract_background(apply_noise_chain(imgE, p), p);

            % Supervisor inputs
            [snrEst(t), snrInfo] = estimate_snr_roi(roi, p);
            sigmaEst(t) = snrInfo.sigma_px;
            [~, nSat(t)] = check_saturation(roi, p);

            % Every method on the same ROI
            for m = 1:nM
                f = str2func(methodNames{m});
                if ismember(methodNames{m}, {'cg', 'wcg'})            % 3 outputs only
                    [xc, yc, st] = f(roi, p);
                    info = struct();
                else
                    [xc, yc, st, info] = f(roi, p);
                    if strcmp(methodNames{m}, 'gauss_fit_std')
                        iterGF(t) = info.iterations;
                    end
                end
                xEst(t, m) = xc;  yEst(t, m) = yc;                    % NaN already on failure
                ok(t, m) = check_result(xc, yc, st, info, roi, p);
            end
        end

        dataCell{k} = struct('S', signals(iS), 'sigma', sigmas(iG), ...
                             'xTrue', xTrue, 'yTrue', yTrue, 'xEst', xEst, 'yEst', yEst, ...
                             'ok', ok, 'snrEst', snrEst, 'sigmaEst', sigmaEst, ...
                             'nSat', nSat, 'iterGF', iterGF);
        fprintf('  setting %2d/%d (sigma %.1f, S %5d) done\n', k, nSet, sigmas(iG), signals(iS));
    end
end
data = [dataCell{:}];   % 1 x nSet struct array
end

%% 2. Single-method baselines --------------------------------------------------
singleSummary = cell(nSet, nM);
singleRms  = NaN(nSet, nM);
singleFail = NaN(nSet, nM);
bestRms    = NaN(nSet, 1);
bestMethod = zeros(nSet, 1);
bestFail   = NaN(nSet, 1);
for k = 1:nSet
    d = data(k);
    for m = 1:nM
        s = error_summary(d.xEst(:, m), d.yEst(:, m), d.xTrue, d.yTrue);
        singleSummary{k, m} = s;
        singleRms(k, m)  = s.rmsRadial;
        singleFail(k, m) = s.failRate;
    end
    eligible = singleFail(k, :) <= failLimit;
    rmsMasked = singleRms(k, :);
    rmsMasked(~eligible) = Inf;
    [bestRms(k), bestMethod(k)] = min(rmsMasked);
    bestFail(k) = singleFail(k, bestMethod(k));
end

fprintf('\nBest single method per setting (failRate <= %.2f):\n', failLimit);
for k = 1:nSet
    fprintf('  sigma %.1f, S %5d: %-14s RMS %.4f px\n', data(k).sigma, data(k).S, ...
            methodNames{bestMethod(k)}, bestRms(k));
end

%% 3. Replay the supervisor for every threshold pair --------------------------
nI = numel(snrCandidates);  nJ = numel(sigmaCandidates);
supRms  = NaN(nI, nJ, nSet);
supFail = NaN(nI, nJ, nSet);
share   = zeros(nI, nJ, nSet, nM + 1);   % last slot = failed
for i = 1:nI
    for j = 1:nJ
        for k = 1:nSet
            [xSup, ySup, used] = replaySupervisor(data(k), snrCandidates(i), ...
                                                  sigmaCandidates(j), p0, methodNames);
            s = error_summary(xSup, ySup, data(k).xTrue, data(k).yTrue);
            supRms(i, j, k)  = s.rmsRadial;
            supFail(i, j, k) = s.failRate;
            for m = 1:nM
                share(i, j, k, m) = mean(used == m);
            end
            share(i, j, k, nM + 1) = mean(used == 0);
        end
    end
end
ratio = supRms ./ reshape(bestRms, 1, 1, nSet);     % 1 = as good as the best single method

%% 4. Score each threshold pair ----------------------------------------------
switch scoreRule
    case 'mean',     score = mean(ratio, 3);                 % lower is better
    case 'max',      score = max(ratio, [], 3);              % lower is better
    case 'within10', score = -sum(ratio <= 1.10, 3);         % negated: lower is better
    otherwise, error('tune_supervisor:scoreRule', 'Unknown scoreRule "%s".', scoreRule);
end
% Constraint: supervisor may not fail much more often than the best single method
tooManyFails = any(supFail > reshape(bestFail, 1, 1, nSet) + failMargin, 3);
score(tooManyFails) = Inf;

% Tie-breaker: fewer trials sent to gauss_fit_std (cost)
gfShare = mean(share(:, :, :, strcmp(methodNames, 'gauss_fit_std')), 3);
[~, idx] = min(score(:) + 1e-9 * gfShare(:));
[iBest, jBest] = ind2sub([nI nJ], idx);
snrBest   = snrCandidates(iBest);
sigmaBest = sigmaCandidates(jBest);
assert(isfinite(score(iBest, jBest)), ...
       'No threshold pair meets the failure constraint - loosen failMargin or check the data.');

fprintf('\nDesign: lowSnrMethodRule = %s\n', designTag);
fprintf('Chosen (scoreRule = %s): snr_switch = %g, sigma_switch_px = %g, score = %.4f\n', ...
        scoreRule, snrBest, sigmaBest, score(iBest, jBest));
gfIdx = strcmp(methodNames, 'gauss_fit_std');
fprintf('Share of trials sent to gauss_fit_std (all settings): %.3f\n', ...
        mean(share(iBest, jBest, :, gfIdx), 'all'));
fprintf('Supervisor vs best single method at the chosen pair:\n');
for k = 1:nSet
    fprintf('  sigma %.1f, S %5d: sup RMS %.4f, best %.4f (%-13s) ratio %.2f, fail %.3f\n', ...
            data(k).sigma, data(k).S, supRms(iBest, jBest, k), bestRms(k), ...
            methodNames{bestMethod(k)}, ratio(iBest, jBest, k), supFail(iBest, jBest, k));
end

%% 5. Check the replay against the real supervisor -------------------------
checkSettings = unique([1, round(nSet / 2), nSet]);
for k = checkSettings
    p = p0;  p.psf.sigma_px = data(k).sigma;  p.star.signal_e = data(k).S;
    p.supervisor.snr_switch = snrBest;  p.supervisor.sigma_switch_px = sigmaBest;
    rng(p0.sim.tuning_seed + k);                       % same seed -> same ROIs as step 1
    xReal = NaN(nTrials, 1);  yReal = NaN(nTrials, 1);
    for t = 1:nTrials
        imgE = generate_spot(p);
        roi  = subtract_background(apply_noise_chain(imgE, p), p);
        [xReal(t), yReal(t)] = supervisor(roi, p);
    end
    [xRep, yRep] = replaySupervisor(data(k), snrBest, sigmaBest, p0, methodNames);
    match = (abs(xReal - xRep) < 1e-12 | (isnan(xReal) & isnan(xRep))) & ...
            (abs(yReal - yRep) < 1e-12 | (isnan(yReal) & isnan(yRep)));
    assert(all(match), 'Replay and supervisor.m disagree in setting %d (%d trials) - fix before trusting.', ...
           k, nnz(~match));
end
fprintf('\nReplay matches supervisor.m on settings %s.\n', mat2str(checkSettings));

%% 6. Figures and save --------------------------------------------------------
methodLabels = {'CG', 'WCG', 'FGF', 'GF'};

% Figure A: score over the threshold grid
figA = figure('Name', 'Supervisor tuning score', 'Color', 'w');
imagesc(1:nJ, 1:nI, score);  colorbar;  hold on;
plot(jBest, iBest, 'wx', 'MarkerSize', 14, 'LineWidth', 2);  hold off;
set(gca, 'XTick', 1:nJ, 'XTickLabel', string(sigmaCandidates), ...
         'YTick', 1:nI, 'YTickLabel', string(snrCandidates));
xlabel('sigma\_switch\_px');  ylabel('snr\_switch');
title(sprintf('Tuning score (%s, lower is better; Inf = too many failures)', scoreRule));

% Figure B: RMS vs S per sigma, four methods + supervisor
figB = figure('Name', 'Supervisor vs single methods', 'Color', 'w', 'Position', [100 100 1100 750]);
tlB = tiledlayout(2, 2, 'TileSpacing', 'compact');
title(tlB, sprintf('Tuning seed: RMS radial error (snr\\_switch %g, sigma\\_switch %g)', snrBest, sigmaBest));
for iG = 1:nG
    nexttile;  hold on;
    kk = find([data.sigma] == sigmas(iG));
    for m = 1:nM
        plot(signals, singleRms(kk, m), '-o', 'LineWidth', 1);
    end
    plot(signals, squeeze(supRms(iBest, jBest, kk)), 'k-s', 'LineWidth', 2.5);
    hold off;  grid on;  set(gca, 'XScale', 'log', 'YScale', 'log');
    xlabel('S (e^-)');  ylabel('RMS radial error (px)');
    title(sprintf('\\sigma = %.1f px', sigmas(iG)));
end
lgB = legend([methodLabels, {'Supervisor'}], 'Orientation', 'horizontal');
lgB.Layout.Tile = 'south';

% Figure C: which method the supervisor used, per setting
figC = figure('Name', 'Supervisor method shares', 'Color', 'w', 'Position', [100 100 1100 450]);
bar(squeeze(share(iBest, jBest, :, :)), 'stacked');
settingLabels = arrayfun(@(d) sprintf('%.1f/%dk', d.sigma, round(d.S / 1000)), data, ...
                         'UniformOutput', false);
set(gca, 'XTick', 1:nSet, 'XTickLabel', settingLabels, 'XTickLabelRotation', 60);
xlabel('\sigma (px) / S (thousand e^-)');  ylabel('Share of trials');  ylim([0 1]);
legend([methodLabels, {'Failed'}], 'Location', 'eastoutside');
title('Method chosen by the supervisor at the tuned thresholds');

% Save
if ~exist(fullfile('results', 'tuning'), 'dir'), mkdir(fullfile('results', 'tuning')); end
if ~loadSaved
    save(savedFile, 'data', 'nTrials');                 % the raw trials, reused by loadSaved
end
save(fullfile('results', 'tuning', ['tune_supervisor_' designTag '.mat']), 'singleSummary', ...
     'singleRms', 'singleFail', 'bestRms', 'bestMethod', 'supRms', 'supFail', 'share', ...
     'score', 'scoreRule', 'failLimit', 'failMargin', 'snrCandidates', 'sigmaCandidates', ...
     'snrBest', 'sigmaBest', 'nTrials', 'methodNames');
fprintf('\nSaved results/tuning/tune_supervisor_%s.mat\n', designTag);
fprintf('Now set in params_baseline (tuned on tuning_seed, tune_supervisor.m, %s):\n', ...
        char(datetime('today')));
fprintf('  p.supervisor.snr_switch      = %g;\n  p.supervisor.sigma_switch_px = %g;\n', ...
        snrBest, sigmaBest);

% ---- Sanity expectations (from Stage 4 results; check yours look like this) --
% - sigma 0.5, S >= 5,000: FGF and GF best; WCG stuck near 0.07 px
% - sigma >= 1.0: WCG beats FGF; GF close to WCG or better
% - S = 1,000: everything degrades; GF most accurate, FGF fails ~5-10%
% - estimated sigma is inflated at low S (sigma 0.7, S 1,000 gave ~1.37) - this
%   is why rule c (low SNR) comes before rule d (width)

%% ---- Local functions (must be at the END of a script) -----------------------
function [xSup, ySup, used] = replaySupervisor(d, snrSwitch, sigmaSwitch, p0, methodNames)
% Replay supervisor.m's rules on one setting's stored data (user-written).
% used = index into methodNames per trial (0 = failed).
nTrials = numel(d.snrEst);
xSup = NaN(nTrials, 1);  ySup = xSup;  used = zeros(nTrials, 1);
wcgIndex = find(strcmp(methodNames, 'wcg'));
gfIndex  = find(strcmp(methodNames, 'fast_gf'));
lowIndex = find(strcmp(methodNames, p0.supervisor.lowSnrMethodRule));
for t = 1:nTrials
    if d.snrEst(t) <= 0, continue; end                     % rule a: no signal
    chosen = wcgIndex;                                     % rules b and d: wcg
    if d.nSat(t) == 0 && d.snrEst(t) >= snrSwitch && ...
            ~(isfinite(d.sigmaEst(t)) && d.sigmaEst(t) > sigmaSwitch)
        chosen = gfIndex;                                  % rule e: fast_gf
    elseif d.nSat(t) == 0 && d.snrEst(t) < snrSwitch
        chosen = lowIndex;                                 % rule c: low SNR
    end
    if d.ok(t, chosen)
        used(t) = chosen;
    elseif chosen ~= wcgIndex && d.ok(t, wcgIndex)         % fallback to wcg
        used(t) = wcgIndex;
    end
    if used(t) > 0
        xSup(t) = d.xEst(t, used(t));
        ySup(t) = d.yEst(t, used(t));
    end
end
end