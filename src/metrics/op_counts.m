function [ops, cycles] = op_counts(method, N, info, p)
% OP_COUNTS  Analytic operation count (and estimated cycles) for one centroid.

if nargin < 3 || isempty(info), info = struct(); end
n = N^2;
ops = struct('add', 0, 'mul', 0, 'div', 0, 'sqrt', 0, 'exp', 0, 'log', 0, 'cmp', 0);
fields = fieldnames(ops);

switch lower(method)
    case 'cg'
        ops.cmp = n + 1;
        ops.add = 3 * (n - 1);
        ops.mul = 2 * n;
        ops.div = 2;

    case 'wcg'
        ops.cmp = n + 1;
        ops.add = 3 * (n - 1);
        ops.mul = 3 * n;
        ops.div = 2;

    case 'fast_gf'
        if ~isfield(info, 'nPixels')
            error('op_counts:missingInfo', 'fast_gf needs info.nPixels (4th output of fast_gf).');
        end
        fitCount = @(m) struct('add', 20*m - 20 + 47, 'mul', 25*m + 53, ...
                               'div', 11, 'sqrt', 7, 'exp', 1, 'log', m, 'cmp', 0);
        firstFit  = fitCount(9); 
        secondFit = fitCount(info.nPixels);
        between = struct('add', 4*n, 'mul', 5*n, 'div', n, 'sqrt', 0, ...
                         'exp', n, 'log', 0, 'cmp', 4*n);

        for i = 1:numel(fields)
            ops.(fields{i}) = firstFit.(fields{i}) + secondFit.(fields{i}) + between.(fields{i});
        end

    case 'gauss_fit_std'
        if ~isfield(info, 'iterations')
            error('op_counts:missingInfo', 'gauss_fit_std needs info.iterations (4th output).');
        end
        k = max(0, info.iterations);
        initOps = op_counts('wcg', N, struct());
        initOps.cmp = initOps.cmp + n;
        initOps.exp = initOps.exp + n;
        initOps.mul = initOps.mul + 6*n;
        initOps.add = initOps.add + 5*n - 1;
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
end