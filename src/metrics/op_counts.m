function [ops, cycles] = op_counts(method, N, info, p)
% OP_COUNTS  Analytic operation count (and estimated cycles) for one centroid.
%
%   ops           = op_counts(method, N, info)
%   [ops, cycles] = op_counts(method, N, info, p)
%
%   Inputs
%     method : 'cg', 'wcg', 'fast_gf', 'gauss_fit_std' (or 'supervisor' later)
%     N      : ROI side (7), so n = N^2 pixels
%     info   : run details that change the count (from the method's 4th output):
%                fast_gf       -> info.nPixels (|U| in step 2); step 1 uses 9 (box3)
%                gauss_fit_std -> info.iterations
%              pass struct() for cg / wcg
%     p      : parameter struct (only needed for cycles; uses p.proc.cyclesPerOp)
%
%   Outputs
%     ops    : struct with counts of each operation class:
%                add (incl. subtract), mul, div, sqrt, exp, log, cmp (compare/abs/max)
%     cycles : estimated cycles = sum over classes of count * cyclesPerOp
%
%   Why this exists: Stage 8 measures cycles on the board. This gives the
%   PREDICTION to compare against. The gap between predicted and measured
%   cycles is itself a result - it is how you "estimate model accuracy"
%   (rubric, Complex problem solving, Exemplary). It also lets you explain WHY a
%   method costs what it costs (e.g. GF's exp calls per iteration).
%
%   Counting rules (state these in the report):
%   - Count what the C code on the MCU will do, not what MATLAB does
%     internally (e.g. Fast GF in MATLAB uses QR via '\'; if the C code solves
%     the 5x5 normal equations, count that).
%   - Pixel coordinates X, Y and x^2, y^2 are constants (precomputed tables),
%     so building them costs nothing per star.
%   - A sum of n values is n - 1 adds; a dot product of length n is n mul + n - 1 add.
%   - The 5x5 solves are counted as Cholesky + forward/back substitution:
%     ~45 mul, ~45 add, 5 sqrt, 5 div (rough; restate if the C code differs).
%   - Ignore loop overhead and memory loads here; they show up as the gap to
%     the measured cycles.

if nargin < 3 || isempty(info), info = struct(); end
n = N^2;
ops = struct('add', 0, 'mul', 0, 'div', 0, 'sqrt', 0, 'exp', 0, 'log', 0, 'cmp', 0);
fields = fieldnames(ops);

switch lower(method)
    case 'cg'
        % clip:            n compares (max with 0)
        % DN = sum(roi):   n - 1 adds                              ([Liebe] Eq. 9)
        % sum(X .* roi):   n mul + (n - 1) add; same for Y          (Eq. 10-11)
        % two divisions by DN; one compare for the DN <= 0 guard
        ops.cmp = n + 1;
        ops.add = 3 * (n - 1);
        ops.mul = 2 * n;
        ops.div = 2;

    case 'wcg'
        % As cg, plus the weights: W = I, so W .* I is one extra multiply per
        % pixel (I^2); the three sums then run over I^2.        ([Wan] Eq. 2)
        ops.cmp = n + 1;
        ops.add = 3 * (n - 1);
        ops.mul = 3 * n;
        ops.div = 2;

    case 'fast_gf'
        if ~isfield(info, 'nPixels')
            error('op_counts:missingInfo', 'fast_gf needs info.nPixels (4th output of fast_gf).');
        end
        % A fit on m pixels ([Wan] Eq. 15-17):
        %   log: m (ln I)
        %   D (m x 5): I*x^2, I*y^2, I*x, I*y -> 4m mul;  b = -I .* ln I -> m mul
        %   M = D'*D: 15 unique dot products of length m -> 15m mul, 15(m-1) add
        %   D'*b: 5 dot products -> 5m mul, 5(m-1) add
        %   -> 25m mul, 20m - 20 add
        %   5x5 solve (Cholesky, see counting rules): ~45 mul, ~45 add, 5 sqrt, 5 div
        %   Eq. 17: xc, yc, sx, sy, A -> ~8 mul, 6 div, 2 sqrt, 2 add, 1 exp
        fitCount = @(m) struct('add', 20*m - 20 + 47, 'mul', 25*m + 53, ...
                               'div', 11, 'sqrt', 7, 'exp', 1, 'log', m, 'cmp', 0);
        firstFit  = fitCount(9);              % step 1: box3
        secondFit = fitCount(info.nPixels);   % step 2: U from Eq. 21

        % Between the fits, over all n pixels (Eq. 18-21):
        %   candidates (roi > 0): n cmp;  brightest-pixel search: n cmp
        %   S_hat (Eq. 18): per pixel 2 sub, 2 squares, 2 scalings, 1 add, 1 exp, 1 mul by A
        %   N_hat = I - S_hat: n add;  SNR = |S_hat ./ N_hat|: n div + n cmp (abs)
        %   threshold (Eq. 21): n cmp
        between = struct('add', 4*n, 'mul', 5*n, 'div', n, 'sqrt', 0, ...
                         'exp', n, 'log', 0, 'cmp', 4*n);

        for i = 1:numel(fields)
            ops.(fields{i}) = firstFit.(fields{i}) + secondFit.(fields{i}) + between.(fields{i});
        end

    case 'gauss_fit_std'
        if ~isfield(info, 'iterations')
            error('op_counts:missingInfo', 'gauss_fit_std needs info.iterations (4th output).');
        end
        k = max(0, info.iterations);   % counts rejected LM steps too

        % Initial guess: wcg, plus max(I) for A (n cmp), plus the starting cost:
        % model at n pixels (~5 mul, ~3 add, 1 exp per pixel) and sum of squares
        % (n add for I - S, n mul, n - 1 add).
        initOps = op_counts('wcg', N, struct());
        initOps.cmp = initOps.cmp + n;
        initOps.exp = initOps.exp + n;
        initOps.mul = initOps.mul + 6*n;
        initOps.add = initOps.add + 5*n - 1;

        % Per LM iteration, per pixel:
        %   model + Jacobian: ~13 mul, ~4 add, 1 exp
        %   H = J'*J (15 dot products): 15 mul, 15 add;  J'*r (5): 5 mul, 5 add
        %   residuals r = I - S: 1 add
        %   trial model: ~5 mul, ~3 add, 1 exp;  cost: 1 mul, ~2 add
        %   -> ~39n mul, ~30n add, 2n exp
        % Plus per iteration: damped 5x5 solve (~45 mul, ~45 add, 5 sqrt, 5 div),
        % ~24 add / ~30 mul of small bookkeeping, and ~4 compares (sigma > 0,
        % cost decreased, two convergence tests).
        perIteration = struct('add', 30*n + 69, 'mul', 39*n + 75, ...
                              'div', 5, 'sqrt', 5, 'exp', 2*n, 'log', 0, 'cmp', 4);

        for i = 1:numel(fields)
            ops.(fields{i}) = initOps.(fields{i}) + k * perIteration.(fields{i});
        end

    otherwise
        error('op_counts:unknownMethod', 'Unknown method "%s".', method);
end

% ---- Estimated cycles ------------------------------------------------------
if nargout > 1
    if nargin < 4 || ~isfield(p, 'proc') || ~isfield(p.proc, 'cyclesPerOp')
        error('op_counts:missingCycleModel', ...
              'p.proc.cyclesPerOp is required when requesting cycles.');
    end
    if any(structfun(@isnan, p.proc.cyclesPerOp))
        error('op_counts:cycleModelUnset', ...
              'Set p.proc.cyclesPerOp (board timings) before requesting cycles.');
    end
    cycles = 0;
    for i = 1:numel(fields)
        cycles = cycles + ops.(fields{i}) * p.proc.cyclesPerOp.(fields{i});
    end
end

% ---- Board-dependent inputs (p.proc.cyclesPerOp in params_baseline) --------
% - add/mul/div/sqrt: Cortex-M7 FPU instruction timing (Arm Cortex-M7 TRM).
%   The STM32F767ZI has a double-precision FPU, so double ops are hardware
%   too, but slower than single - use the timings for the precision you run.
% - exp/log: library calls, not single instructions - measure them on the
%   board (time ~1,000 calls with the cycle counter).
%
% Self-checks (in tests/test_metrics.m):
%   op_counts('cg', 7, struct())  -> add 144, mul 98, div 2, cmp 50
%   op_counts('wcg', 7, struct()) -> add 144, mul 147, div 2, cmp 50
%   op_counts('fast_gf', 7, struct('nPixels', 12)) -> exp 51, log 21
%   op_counts('gauss_fit_std', 7, struct('iterations', 6)) -> exp 49 + 6*98 = 637
end