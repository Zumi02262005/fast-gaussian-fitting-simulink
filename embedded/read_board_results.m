%% read_board_results.m - read the harness CSV from the board and check it against MATLAB
% Run from the project root after export_rois_c.m and after flashing the board.
% Not yet run (written without MATLAB access).

%% CONFIG
disp(serialportlist("available"));   % pick the /dev/cu.usbmodem... entry
port = "/dev/cu.usbmodem21303";       % <- set this
clockHz = 216e6;
tol = 1e-10;                         % board vs MATLAB (double); see note at the end
R = load(fullfile('embedded', 'roi_refs.mat'));   % rois, ref [xc yc status], cases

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
lines = lines(:);                    % one line per row (split below needs a column)
disp(lines);

%% 2. Parse
clk = split(lines(startsWith(lines, "CLK,")), ",");
fprintf('SystemCoreClock %s Hz, timer overhead %s cycles, %s calls per ROI\n', clk(2), clk(4), clk(6));
assert(str2double(clk(2)) == clockHz, 'Clock is not %g Hz: check the CubeMX clock tree', clockHz);

roiLines = lines(startsWith(lines, "ROI,"));
F = str2double(split(roiLines, ",", 2));   % columns: tag,k,xc,yc,st,first,min,med,max
F = F(:, 2:end);
nRoi = size(F, 1);
assert(nRoi == size(R.ref, 1), 'Board sent %d ROIs, MATLAB exported %d', nRoi, size(R.ref, 1));

%% 3. Compare and summarise
dx = abs(F(:, 2) - R.ref(:, 1));
dy = abs(F(:, 3) - R.ref(:, 2));
stOK = F(:, 4) == R.ref(:, 3);
bothNaN = isnan(F(:, 2)) & isnan(R.ref(:, 1));
match = (bothNaN | (dx < tol & dy < tol)) & stOK;
T = table(F(:, 1), R.cases(:, 1), R.cases(:, 2), dx, dy, stOK, match, ...
          F(:, 5), F(:, 6), F(:, 7), F(:, 8), F(:, 7) / clockHz * 1e6, ...
          'VariableNames', {'k', 'sigma', 'S', 'dx', 'dy', 'statusOK', 'match', ...
                            'first', 'min', 'median', 'max', 'median_us'});
disp(T);
if all(match)
    fprintf('PASS: board output matches MATLAB on all %d ROIs\n', nRoi);
else
    fprintf('FAIL on ROI(s): %s\n', mat2str(find(~match)'));
end
outDir = fullfile('results', 'board');
if ~isfolder(outDir), mkdir(outDir); end
writetable(T, fullfile(outDir, 'cg_cycles.csv'));

% Note: tiny non-zero dx/dy (~1e-15) are normal: GCC may fuse a*b+c into one
% FMA instruction (one rounding instead of two). Bigger differences = a real bug.