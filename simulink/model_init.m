function io = model_init(rate_Hz, varargin)
% MODEL_INIT  Parameters for the Stage 9 I/O timing model (simulink/star_tracker_io.slx)
%   and an analytic prediction of what that model should show.

%% Options
o = struct('ioDesign', 'roi_spi', 'costMode', 'sweepMean', 'setting', 1, 'blockK', 16, ...
           'fSpi_Hz', 27e6, 'precisionScale', 1, 'nFrames', 3, 'Ts_s', 2e-6, 'seed', 2000);
for k = 1:2:numel(varargin)
    if ~isfield(o, varargin{k}), error('model_init:option', 'Unknown option ''%s''.', varargin{k}); end
    o.(varargin{k}) = varargin{k+1};
end

root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'params'));
p = supervisor_for_rate(params_baseline(), rate_Hz);

io = struct();
io.opt      = o;
io.rate_Hz  = rate_Hz;
io.Ts_s     = o.Ts_s;
io.fCpu_Hz  = p.proc.clock_MHz * 1e6;
io.T_s      = 1 / rate_Hz;
io.exp_s    = p.noise.exposure_ms / 1000;
io.nStar    = round(p.timing.stars_per_frame);
io.cpuShare = p.timing.cpu_share;

%% Sensor readout (CMV4000, 10-bit, 16 LVDS channels)
nRows        = p.sensor.array_px;
fClkIn_Hz    = 48e6;
nCh          = 16;
io.tRow_s    = (16 / nCh) * 129 / fClkIn_Hz;
io.tReadout_s = nRows * io.tRow_s;
io.nPx       = p.sensor.array_px^2;
N            = p.sensor.roi_size_px;

%% Link and processing constants
bytesPx        = 2;
io.roiBytes    = N^2 * bytesPx + 4;
io.fSpi_Hz     = o.fSpi_Hz;
io.tCsGap_s    = 1e-6;
io.tFpgaLat_s  = 10e-6;
io.isrCycles   = 200; 
io.cmpCycles   = p.proc.cyclesPerOp.cmp;
io.fDcmi_px_s  = 54e6;

%% Per-star centroiding cost (board-measured, Stage 6)
S = load(fullfile(root, 'results', 'sweep', 'accuracy_sweep.mat'), 'costs', 'rates', 'settings');
r = find(S.rates == rate_Hz, 1);
switch o.costMode
    case 'sweepMean',    c = mean(S.costs(:, r), 'omitnan');
    case 'worstSetting', [c, kw] = max(S.costs(:, r)); io.costSetting = S.settings(kw).label;
    case 'setting',      c = S.costs(o.setting, r);  io.costSetting = S.settings(o.setting).label;
    otherwise, error('model_init:costMode', 'Unknown costMode ''%s''.', o.costMode);
end
io.cyclesStar = c * o.precisionScale;
io.tStar_s    = io.cyclesStar / io.fCpu_Hz;

%% Design-specific block structure
rng(o.seed);
switch o.ioDesign
    case 'roi_spi'
        io.K          = o.blockK;
        io.tXferRoi_s = io.roiBytes * 8 / io.fSpi_Hz + io.tCsGap_s;
        io.tXferBlock_s = 0;
        io.preCyclesBlock = 0;
        io.memBuffer_B = 2 * io.K * io.roiBytes;
        io.memNote     = 'MCU SRAM (ping-pong)';
    case 'frame_spi'
        io.K          = io.nStar;
        io.tXferRoi_s = 0;
        io.tXferBlock_s = max(io.tReadout_s, io.nPx * bytesPx * 8 / io.fSpi_Hz);
        io.preCyclesBlock = io.nPx * io.cmpCycles;
        io.memBuffer_B = (N + 1) * p.sensor.array_px * bytesPx;
        io.memNote     = 'MCU SRAM (row ring buffer)';
    case 'dcmi_sdram'
        io.K          = io.nStar;
        io.tXferRoi_s = 0;
        io.tXferBlock_s = max(io.tReadout_s, io.nPx / io.fDcmi_px_s);
        io.preCyclesBlock = io.nPx * io.cmpCycles;
        io.memBuffer_B = io.nPx * bytesPx;
        io.memNote     = 'external SDRAM (not on the Nucleo)';
    otherwise
        error('model_init:ioDesign', 'Unknown ioDesign ''%s''.', o.ioDesign);
end

% ROI-ready times (absolute, all frames). Frame n: exposure [nT, nT+exp], readout starts at
% nT+exp (interleaved readout). Star rows uniform; an ROI is ready when its last row is read.
ready = zeros(io.nStar, o.nFrames);
for n = 1:o.nFrames
    t0 = (n - 1) * io.T_s + io.exp_s;
    switch o.ioDesign
        case 'roi_spi'
            yc = sort(randi([4, nRows - 3], io.nStar, 1));
            ready(:, n) = t0 + (yc + 3) * io.tRow_s + io.tFpgaLat_s;
        otherwise
            ready(:, n) = t0;
    end
end
io.ready_s  = ready;
io.tExpEnd_s = (0:o.nFrames-1) * io.T_s + io.exp_s;

%% Ticks for the Simulink/Stateflow model
tk = @(t) round(t / io.Ts_s);
io.tick.T        = tk(io.T_s);
io.tick.expEnd   = tk(io.tExpEnd_s);
io.tick.ready    = tk(ready(:)).';
io.tick.xferRoi  = tk(io.tXferRoi_s);
io.tick.xferBlock = tk(io.tXferBlock_s);
io.tick.isr      = max(1, tk(io.isrCycles / io.fCpu_Hz));
io.tick.star     = max(1, tk(io.tStar_s));
io.tick.preBlock = tk(io.preCyclesBlock / io.fCpu_Hz);
io.stopTime_s    = (o.nFrames - 1) * io.T_s + io.exp_s + io.T_s;

%% Analytic prediction (what the Simulink model should reproduce)
io.pred = predictTiming(io);

if nargout == 0
    exportFlat(io);
    printSummary(io);
    clear io
end
end

%% ---------------------------------------------------------------------------------------
function pr = predictTiming(io)
% Tandem queue: FPGA FIFO -> SPI/DMA (one block at a time, needs a free ping-pong half)
nF = size(io.ready_s, 2);
R = []; Kb = []; fr = [];
for n = 1:nF
    nb = ceil(io.nStar / io.K);
    for b = 1:nb
        idx = (b - 1) * io.K + 1 : min(b * io.K, io.nStar);
        R(end+1) = io.ready_s(idx(end), n);
        Kb(end+1) = numel(idx);
        fr(end+1) = n;
    end
end
nB = numel(R); S = zeros(1, nB); D = S; P = S; C = S; cpu = S;
for b = 1:nB
    prevD = 0; prevC = 0; free2 = 0;
    if b > 1, prevD = D(b-1); prevC = C(b-1); end
    if b > 2, free2 = C(b-2); end
    S(b) = max([R(b), prevD, free2]);
    D(b) = S(b) + Kb(b) * io.tXferRoi_s + io.tXferBlock_s;
    P(b) = max(D(b), prevC);
    cpu(b) = (io.isrCycles + io.preCyclesBlock + Kb(b) * io.cyclesStar) / io.fCpu_Hz;
    C(b) = P(b) + cpu(b);
end
% FPGA FIFO occupancy peak (ROIs ready but not yet sent), sampled at DMA starts
allReady = sort(io.ready_s(:)).'; sent = [0, cumsum(Kb(1:end-1))];
fifo = arrayfun(@(b) sum(allReady <= S(b)) - sent(b), 1:nB);
pr.latency_s   = arrayfun(@(n) max(C(fr == n)) - io.tExpEnd_s(n), 1:nF);
pr.firstOut_s  = arrayfun(@(n) min(C(fr == n)) - io.tExpEnd_s(n), 1:nF);
pr.cpuUtil     = sum(cpu) / (nF * io.T_s);
pr.linkUtil    = sum(D - S) / (nF * io.T_s);
pr.deadlineMiss = pr.latency_s > io.T_s;
pr.cpuOverShare = pr.cpuUtil > io.cpuShare;
pr.fifoMax_ROIs = max(fifo);
pr.fifoMax_B    = max(fifo) * io.roiBytes;
pr.blocks = table(fr.', Kb.', R.', S.', D.', P.', C.', ...
    'VariableNames', {'frame', 'K', 'ready', 'dmaStart', 'dmaDone', 'cpuStart', 'cpuDone'});
end

function exportFlat(io)
v = struct('io_Ts', io.Ts_s, 'io_nStar', io.nStar, 'io_K', io.K, 'io_nFrames', io.opt.nFrames, ...
    'io_T', io.tick.T, 'io_expEnd', io.tick.expEnd, 'io_ready', io.tick.ready, ...
    'io_xferRoi', io.tick.xferRoi, 'io_xferBlock', io.tick.xferBlock, 'io_isr', io.tick.isr, 'io_star', io.tick.star, ...
    'io_preBlock', io.tick.preBlock, 'io_stopTime', io.stopTime_s);
f = fieldnames(v);
for k = 1:numel(f), assignin('base', f{k}, v.(f{k})); end
assignin('base', 'io', io);
end

function printSummary(io)
pr = io.pred;
fprintf('\n== Stage 9 I/O model: %s at %g Hz (%d frames, costMode %s) ==\n', ...
    io.opt.ioDesign, io.rate_Hz, io.opt.nFrames, io.opt.costMode);
fprintf('stars/frame %d | cycles/star %.0f (%.1f us) | K %d | readout %.2f ms\n', ...
    io.nStar, io.cyclesStar, 1e6 * io.tStar_s, io.K, 1e3 * io.tReadout_s);
if io.tXferRoi_s > 0
    fprintf('SPI %.1f Mbit/s: %.1f us per ROI, %.2f ms per frame\n', io.fSpi_Hz/1e6, ...
        1e6 * io.tXferRoi_s, 1e3 * io.nStar * io.tXferRoi_s);
else
    fprintf('frame transfer %.1f ms per frame (link busy)\n', 1e3 * io.tXferBlock_s);
end
fprintf('detection preprocessing %.2f M cycles per frame (%.1f ms)\n', ...
    io.preCyclesBlock/1e6, 1e3 * io.preCyclesBlock / io.fCpu_Hz);
fprintf('buffer %.1f KB in %s\n', io.memBuffer_B/1024, io.memNote);
fprintf('PREDICTED latency (exposure end -> last centroid) per frame: %s ms\n', ...
    mat2str(round(1e3 * pr.latency_s, 2)));
fprintf('PREDICTED CPU %.1f%% (allowed %.0f%%) | link %.1f%% | FPGA FIFO peak %d ROIs (%.1f KB) | deadline misses %d\n', ...
    100 * pr.cpuUtil, 100 * io.cpuShare, 100 * pr.linkUtil, pr.fifoMax_ROIs, pr.fifoMax_B/1024, ...
    sum(pr.deadlineMiss));
end
