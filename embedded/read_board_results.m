%% read_board_results.m - read the harness CSV from the board and check it against MATLAB
% Run from the project root after export_rois_c.m and after flashing the board.
% Board lines:  M,method,k,xc,yc,status,first,min,median,max,aux   and   OP,name,prec,cycles
% aux = method diagnostic (Fast GF: nPixels used; -1 = none)
% The MATLAB reference for each method is computed here by calling that method on the
% same ROIs, so a new method on the board needs no change to this script.
% Not yet run (written without MATLAB access).

%% CONFIG
disp(serialportlist("available"));
port = "/dev/cu.usbmodem21203";
clockHz = 216e6;
tol = 1e-10;                         % board vs MATLAB (double); ~1e-15 is normal (FMA)
p = params_baseline;
R = load(fullfile('embedded', 'roi_refs.mat'));   % rois, cases
outDir = fullfile('results', 'board');
if ~isfolder(outDir), mkdir(outDir); end

%% 1. Capture one run
s = serialport(port, 115200);
configureTerminator(s, "CR/LF");
s.Timeout = 30;
flush(s);
disp('Press the black RESET button on the Nucleo now...');
lines = strings(0, 1);
started = false;
while true
    L = readline(s);
    if isempty(L)
        clear s
        error('Timed out: check the port, the baud rate (115200) and that the board was reset');
    end
    L = strtrim(L);
    if L == "BEGIN", started = true; continue; end
    if L == "END", break; end
    if started, lines(end + 1, 1) = L; end %#ok<SAGROW>
end
clear s
lines = lines(:);

%% 2. Clock
clk = split(lines(startsWith(lines, "CLK,")), ",");
fprintf('SystemCoreClock %s Hz, timer overhead %s cycles, %s calls per ROI\n', clk(2), clk(4), clk(6));
assert(str2double(clk(2)) == clockHz, 'Clock is not %g Hz: check the CubeMX clock tree', clockHz);

%% 3. Methods: compare with MATLAB, summarise cycles
mLines = lines(startsWith(lines, "M,"));
F = split(mLines, ",", 2);           % M,method,k,xc,yc,st,first,min,med,max,aux
method = F(:, 2);
V = str2double(F(:, 3:end));         % k,xc,yc,st,first,min,med,max,aux
n = size(V, 1);
ref = NaN(n, 3);
for i = 1:n
    k = V(i, 1);
    [xr, yr, sr] = feval(char(method(i)), R.rois(:, :, k), p);
    ref(i, :) = [xr yr sr];
end
dx = abs(V(:, 2) - ref(:, 1));
dy = abs(V(:, 3) - ref(:, 2));
stOK = V(:, 4) == ref(:, 3);
bothNaN = isnan(V(:, 2)) & isnan(ref(:, 1));
match = (bothNaN | (dx < tol & dy < tol)) & stOK;
T = table(method, V(:, 1), R.cases(V(:, 1), 1), R.cases(V(:, 1), 2), dx, dy, stOK, match, ...
          V(:, 5), V(:, 6), V(:, 7), V(:, 8), V(:, 7) / clockHz * 1e6, V(:, 9), ...
          'VariableNames', {'method', 'k', 'sigma', 'S', 'dx', 'dy', 'statusOK', 'match', ...
                            'first', 'min', 'median', 'max', 'median_us', 'aux'});
disp(T);
if all(match)
    fprintf('PASS: board output matches MATLAB on all %d method/ROI pairs\n', n);
else
    fprintf('FAIL on rows: %s\n', mat2str(find(~match)'));
end
writetable(T, fullfile(outDir, 'method_cycles.csv'));

% Per-method summary
[g, names] = findgroups(method);
summ = table(names, splitapply(@median, V(:, 7), g), splitapply(@min, V(:, 7), g), ...
             splitapply(@max, V(:, 7), g), 'VariableNames', {'method', 'median_cycles', ...
             'min_of_medians', 'max_of_medians'});
disp(summ);

%% 4. cyclesPerOp micro-benchmarks (OP lines from bench_ops.c), if present
opLines = lines(startsWith(lines, "OP,"));
if ~isempty(opLines)
    O = split(opLines, ",", 2);      % OP,name,prec,cycles
    opT = table(O(:, 2), O(:, 3), str2double(O(:, 4)), ...
                'VariableNames', {'op', 'precision', 'cycles'});
    disp(opT);
    writetable(opT, fullfile(outDir, 'ops_cycles.csv'));
end

%% 5. Fast GF linear algebra alone (LA lines from bench_linalg.c), if present
laLines = lines(startsWith(lines, "LA,"));
if ~isempty(laLines)
    A = split(laLines, ",", 2);      % LA,func,n,cycles,result
    laT = table(A(:, 2), str2double(A(:, 3)), str2double(A(:, 4)), str2double(A(:, 5)), ...
                'VariableNames', {'func', 'n', 'cycles', 'rank_result'});
    disp(laT);
    writetable(laT, fullfile(outDir, 'linalg_cycles.csv'));
end