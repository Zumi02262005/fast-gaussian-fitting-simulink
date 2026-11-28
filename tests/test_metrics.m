% TEST_METRICS  Checks for src/metrics (accuracy metrics and op_counts).
%
% Run from the project root (with src/ on the path):
%   >> test_metrics
%
% Small hand-checkable example used throughout:
%   trial 1: estimate (4.3, 4.0), truth (4, 4) -> dx 0.3, dy 0,   e 0.3
%   trial 2: estimate (4.0, 4.4), truth (4, 4) -> dx 0,   dy 0.4, e 0.4
%   trial 3: failed (NaN)

xEst  = [4.3 4   NaN];
yEst  = [4   4.4 4  ];
xTrue = [4   4   4  ];
yTrue = [4   4   4  ];
tol   = 1e-4;

fprintf('\n==== src/metrics ====\n');

%% centroid_error
[dx, dy, e] = centroid_error(xEst, yEst, xTrue, yTrue);
assert(all(abs(dx(1:2) - [0.3; 0]) < tol) && isnan(dx(3)), 'centroid_error: dx wrong');
assert(all(abs(dy - [0; 0.4; 0]) < tol), 'centroid_error: dy wrong');
assert(all(abs(e(1:2) - [0.3; 0.4]) < tol) && isnan(e(3)), 'centroid_error: e wrong');
fprintf('%-16s pass\n', 'centroid_error');

%% rms_error
[rR, rX, rY, nU] = rms_error(xEst, yEst, xTrue, yTrue);
assert(abs(rR - 0.3536) < tol && abs(rX - 0.2121) < tol && abs(rY - 0.2828) < tol && nU == 2, ...
       'rms_error wrong: %.4f %.4f %.4f %d', rR, rX, rY, nU);
assert(abs(rR^2 - (rX^2 + rY^2)) < 1e-12, 'rms_error: radial^2 ~= x^2 + y^2');
fprintf('%-16s pass\n', 'rms_error');

%% mean_error
[m, n] = mean_error(xEst, yEst, xTrue, yTrue);
assert(abs(m - 0.35) < tol && n == 2, 'mean_error wrong: %.4f, %d (expect 0.35, 2)', m, n);
fprintf('%-16s pass\n', 'mean_error');

%% error_summary
s = error_summary(xEst, yEst, xTrue, yTrue);
expected = struct('nTrials', 3, 'nFailed', 1, 'failRate', 1/3, 'biasX', 0.15, 'biasY', 0.2, ...
                  'rmsRadial', 0.3536, 'meanE', 0.35, 'medianE', 0.35, 'p95E', 0.4);
f = fieldnames(expected);
for k = 1:numel(f)
    assert(abs(s.(f{k}) - expected.(f{k})) < tol, 'error_summary.%s = %.4f (expect %.4f)', ...
           f{k}, s.(f{k}), expected.(f{k}));
end
% All-failed case: same fields, all statistics NaN
sAll = error_summary([NaN NaN], [NaN NaN], [4 4], [4 4]);
assert(isequal(sort(fieldnames(sAll)), sort(fieldnames(s))), 'error_summary: field sets differ');
assert(sAll.failRate == 1 && isnan(sAll.rmsRadial) && isnan(sAll.meanE), 'error_summary: all-failed case');
fprintf('%-16s pass\n', 'error_summary');

%% op_counts (CG worked example, WCG)
ops = op_counts('cg', 7, struct());
assert(ops.add == 144 && ops.mul == 98 && ops.div == 2 && ops.cmp == 50, 'op_counts cg wrong');
ops = op_counts('wcg', 7, struct());
assert(ops.add == 144 && ops.mul == 147 && ops.div == 2 && ops.cmp == 50, 'op_counts wcg wrong');
% Fast GF: 1 exp per fit (A, Eq. 17) + 49 for S_hat between the fits (Eq. 18);
% log: 9 (step 1, box3) + 12 (step 2)
ops = op_counts('fast_gf', 7, struct('nPixels', 12));
assert(ops.exp == 51 && ops.log == 21, 'op_counts fast_gf: exp %d (51), log %d (21)', ops.exp, ops.log);
% GF: 49 exp for the starting cost + 6 iterations x (49 model+Jacobian + 49 trial model)
ops = op_counts('gauss_fit_std', 7, struct('iterations', 6));
assert(ops.exp == 637, 'op_counts gauss_fit_std: exp %d (expect 637)', ops.exp);
% GF cost must include the WCG initial guess: more multiplies than WCG alone
opsWcg = op_counts('wcg', 7, struct());
assert(ops.mul > opsWcg.mul, 'op_counts gauss_fit_std: init guess missing');
fprintf('%-16s pass (cg, wcg, fast_gf, gauss_fit_std)\n', 'op_counts');

fprintf('\nAll metrics checks passed.\n');