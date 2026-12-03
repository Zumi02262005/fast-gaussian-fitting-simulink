function p = params_baseline()
% PARAMS_BASELINE  Baseline (default) simulation parameters.
%
% References (equation and table numbers used in the comments below):
%   [Wei]      Wei et al. 2014, Exposure Time Optimization for Highly Dynamic Star Trackers
%              Eq. 2 (star signal from magnitude), Eq. 6 (PSF integrated over a pixel),
%              Eq. 7 (noise sum), Eq. 8 (SNR of second-type pixels), Eq. 9 (detection
%              magnitude Mv), Eq. 10 (stars per frame), Eq. 13 (gain), Table 2 (eta), Table 3
%   [Wan]      Wan et al. 2018, Star Centroiding Based on Fast Gaussian Fitting
%              Eq. 11 (phi(r)), Eq. 19-21 (pixel SNR and selection), Sec. 3.1-3.3
%   [Tang]     Tang et al. 2025, Multi-Centroid Extraction ... Star Trail, Sec. 4.1
%   [Trujillo] Trujillo et al., The effects of seeing on Sersic profiles II (Moffat), Eq. A1
%   [Nahlik]   Nahlik & Stys, Microscope point spread function ... (Airy disk)
%   [Liebe]    Liebe 2002, Accuracy Performance of Star Trackers - A Tutorial
%   [CMV4000]  ams CMV4000 image sensor datasheet

%% Sensor
p.sensor.pixel_pitch_um     = 5.5;    % [Tang] Sec. 4.1; [Wei] Table 3
p.sensor.array_px           = 2048;   % pixels per side (2048 x 2048); [Wei] Table 3; [CMV4000]
p.sensor.roi_size_px        = 7;      % N for an NxN ROI; assumed
% NOTE: 7x7 truncates the star at sigma = 1.5 px (+/-3 sigma spans ~9 px).
% Rule of thumb N >= 6*sigma + 1; [Wan] Sec. 3.1 used a 31x31 window.
p.sensor.adc_bits           = 10;     % [CMV4000] (10-bit mode; 12-bit also available)
% [Wei] Table 3 and [Tang] Sec. 4.1 simulate 8 bits, but the real CMV4000 has no 8-bit mode.
p.sensor.full_well_e        = 13500;  % sets saturation; [Wei] Table 3; [CMV4000]
p.sensor.gain_e_per_DN      = p.sensor.full_well_e / 2^p.sensor.adc_bits;  % ~13.18 e-/DN
% Full well maps to the top of the ADC range: [Wei] Eq. 13 (I_k = 2^q / N_well * S_k).
% Quantization noise = gain / sqrt(12) ~ 3.8 e- rms ([Wei] Table 1, n_ADC).
p.sensor.adc_max_DN         = 2^p.sensor.adc_bits - 1;  % 1023 DN; ADC clips at ~13,487 e-
p.sensor.black_level_DN     = 10;    % decision; noise floor is ~1-3 DN at 10 bits, so ~10 DN is enough
% With a 10 DN black level the ADC ceiling is (1023 - 10) x gain ~ 13,355 e-.
p.sensor.qe                 = 0.6;    % quantum efficiency x fill factor (0 to 1); [Wei] Table 3
% qe enters only the magnitude-to-electron conversion ([Wei] Eq. 2); signal_e is already in electrons.
p.sensor.roundRule          = 'round';     % decision: 'round' or 'floor'
p.sensor.pixelCoordRule     = 'integer';     % decision: pixel-centre convention (papers differ); keep one everywhere

%% Optics
p.optics.focal_length_mm    = 42;     % [Tang] Sec. 4.1 ([Wei] Table 3 uses 44.16 mm)
% Our sensor combines [Tang]'s optics with [Wei]'s detector.
p.optics.aperture_dia_mm    = 40;     % [Wei] Table 3
p.optics.transmittance      = 0.85;   % optical transmittance (0 to 1); [Wei] Table 3
p.optics.plate_scale_arcsec = (p.sensor.pixel_pitch_um * 1e-3 / p.optics.focal_length_mm) * 206265;  % ~27.0 arcsec/px
p.optics.fov_deg            = 2 * atand(p.sensor.array_px * p.sensor.pixel_pitch_um * 1e-3 / 2 ...
                                        / p.optics.focal_length_mm);  % ~15.3 deg (square FOV side)

%% PSF
p.psf.modelRule             = 'gaussian';  % 'gaussian', 'moffat' or 'airy'
p.psf.sigma_px              = 0.7;    % PSF width (Gaussian radius = sigma); [Wei] Table 3
p.psf.moffat_beta           = 2.5;    % [Trujillo]
p.psf.fwhm_factor           = 2.355;  % FWHM = fwhm_factor * sigma (= sqrt(8 ln 2)), used to match PSF shapes;
                                      % [Trujillo] Appendix A, before Eq. A4
p.psf.airy_width            = 'fwhm';    % TBD: matched by FWHM, or from wavelength and f-number; [Nahlik]
p.psf.subpixel_grid_n       = 20;    % decision; sub-points per pixel side (M), Moffat and Airy only
% Pixel integration follows [Wei] Eq. 6. Choose M by comparing Gaussian sub-grid
% integration against the exact erf values.

%% Star
p.star.signal_e             = 5000;   % total electrons per star (sweep this to vary SNR)
% Baseline stays below full well for every PSF in params_sweeps.
% Centered star at sigma = 0.5 px puts ~46.6% of S in the peak pixel.
% At 10 bits the ADC clips at ~13,487 e-, so S must stay below ~28,900 e-
% without offset, or ~28,700 e- with a 10 DN black level.
% True centroid is drawn per trial, uniform within the central pixel
% (see generate_spot); [Wan] Sec. 3.3.

%% Noise
p.noise.dark_current_e_per_s = 125;   % electrons per pixel per second at 25 C; [Wei] Table 3; [CMV4000]
p.noise.exposure_ms          = 100;   % [Tang] Sec. 4.1; must not exceed the frame period (see update_rate_Hz)
p.noise.read_noise_e         = 13;    % electrons rms ("temporal noise"); [Wei] Table 3; [CMV4000]
p.noise.fpn_e                = 35;    % fixed pattern noise rms; [Wei] Table 3 (worst case;
                                      % [CMV4000] bound is < 1 LSB, ~13.5 e-). Set to 0 to turn off.
p.noise.fpnRule              = 'random';  % decided: new random FPN map every trial ([Wei] Eq. 7 treatment)
p.noise.prnu                 = 0.01;  % photo-response non-uniformity (fraction); [Wei] Table 3. Set to 0 to turn off.
p.noise.prnuRule             = 'random';    % decision: 'random' (per trial) or 'fixed' (one map for all trials)
p.noise.bg_level_e           = 0;   % decision; nominal background electrons per pixel per frame
% Options: 0, or zodiacal light ~1-4 e-/px per 100 ms (cite Leinert et al. 1998).
% Raised background for the disturbance sweep is set in params_sweeps (k multiples).
p.noise.bgSubtractionRule    = 'known';   % decided: processor is given the true mean; subtraction failure is out of scope
% Switches for validation tests (FPN and PRNU are turned off by setting their value to 0)
p.noise.enableShot           = true;
p.noise.enableRead           = true;
p.noise.enableDark           = true;
p.noise.enableQuant          = true;
% Chain order (apply_noise_chain): dark + background -> PRNU -> Poisson -> full-well clip
%   -> FPN + read noise -> gain, black level, rounding -> ADC clip

% Noise floor (no star, no background): [Wei] Eq. 7 without the signal terms.
% Used for the background sweep (sigma_0) and the detection limit below.
p.noise.dark_e               = p.noise.dark_current_e_per_s * p.noise.exposure_ms / 1000;  % 12.5 e-
p.noise.noise_floor_e        = sqrt(p.noise.dark_e + p.noise.read_noise_e^2 + p.noise.fpn_e^2 ...
                                    + p.sensor.gain_e_per_DN^2 / 12);  % ~37.7 e- (n_DC, n_TN, n_FPN, n_ADC)

%% Detection
p.detect.snrRule             = 'wei_eq8';    % decision: 'wei_eq8', 'liebe' or 'integrated' (truth SNR for plots)
p.detect.neighbourRule       = 'four';  % second-type pixels for a static star: 'four' (side neighbours) or 'eight'
% Note: [Wei] Eq. 8 uses the second-type pixels next to the brightest, not the peak pixel.
p.detect.detect_threshold    = 5;     % V_sn, minimum SNR to count as a star; [Wei] Table 3 ([Liebe] uses 5 sigma)

% Star brightness model, [Wei] Eq. 2:
%   mu_0 = tau_A * tau_0 * E_0 * 2.512^(-Mv) * (pi D^2 / 4) * T_e * QE * K_fill / E_ph
p.detect.e0_W_per_mm2        = 2.96e-14;  % flux of a magnitude-0 star; [Wei] after Eq. 2
p.detect.tau_atm             = 1.0;   % atmospheric transmissivity; 1 in orbit ([Wei] Table 3 uses 0.9 for ground tests)
p.detect.wavelength_nm       = 550;   % assumption: mean photon wavelength for E_ph ([Wei] does not state E_ph)
p.detect.photon_energy_J     = 6.626e-34 * 2.998e8 / (p.detect.wavelength_nm * 1e-9);  % E_ph ~ 3.6e-19 J
p.detect.mag0_e              = p.detect.tau_atm * p.optics.transmittance * p.detect.e0_W_per_mm2 ...
                               * (pi * p.optics.aperture_dia_mm^2 / 4) * (p.noise.exposure_ms / 1000) ...
                               * p.sensor.qe / p.detect.photon_energy_J;  % ~5.2e6 e- for a magnitude-0 star
% Label any signal S with a magnitude: Mv = -2.5 * log10(S / mag0_e).

% Detection magnitude, [Wei] Eq. 9 (solves [Wei] Eq. 8 for the faintest detectable star):
p.detect.eta                 = 0.113;  % decided: mean second-type share for neighbourRule = 'four' at sigma 0.7
                                      % (own spot model); [Wei] Table 2's 0.0831 is the 8-neighbour equivalent
V  = p.detect.detect_threshold;
P  = p.noise.prnu;
R2 = p.noise.noise_floor_e^2;           % n_DC^2 + n_TN^2 + n_FPN^2 + n_ADC^2
s2nd_e = (V^2 + sqrt(V^4 + 4 * (1 - V^2 * P^2) * V^2 * R2)) / (2 * (1 - V^2 * P^2));  % ~202 e- per second-type pixel
p.detect.mv_limit            = log(p.detect.mag0_e * p.detect.eta / s2nd_e) / log(2.512);  % ~8.67
p.detect.min_signal_e        = s2nd_e / p.detect.eta;  % ~1,790 e-: faintest detectable star (total signal)
% Stars below min_signal_e (S = 1,000 in the main sweep; S = 2,000 is now above it) are below the detection threshold:
% treat them as a stress case, not a normal faint star.

%% Centroiding
p.centroid.wcgWeightRule     = 'intensity';  % W_i = I_i (squared gray centroid); [Wan] Eq. 2, Sec. 1
p.centroid.fgfInitRule       = 'box3';  % 3x3 around the brightest pixel; deviation from [Wan] Sec. 2.4
                                      % 'top5', which is singular when the 5 pixels span only 2 rows/columns
p.centroid.fgf_T             = 3;     % Fast GF keeps pixels with estimated SNR > T; [Wan] Eq. 21, Sec. 3.2
% phi(r) stays within (0.81, 1.15) for SNR > 3; [Wan] Eq. 11, Fig. 2.
p.centroid.fgf_min_px        = 5;     % Fast GF needs at least this many pixels; [Wan] Sec. 2.4, Sec. 3.2
p.centroid.fgfSolveRule      = 'normal'; % 'qr' = as written (rank SVD + n-by-5 pivoted QR, ~127k cycles on the F767)
                                        % 'normal' = 5x5 normal equations ([Wan] Eq. 16), centred coords, Cholesky
p.centroid.fgfPivotTol       = 1e-8;   % 'normal': fail if min Cholesky pivot ratio R(j,j)^2/M(j,j) < tol;
                                        % reproduces rank(D) < 5 in 100% of 22,720 simulated fits
                                        % (singular <= 1.2e-14, full rank >= 2.2e-3); recheck for single (Stage 7)
p.centroid.fgfPivotTolSingle = 1e-4;   % DECIDED 2026-12-03 (Stage 7): single-precision build. 1e-5 is the smallest
                                        % tol at which single matches double (0 bad accepts); 1e-4 adds a 10x margin
                                        % for board-vs-MATLAB rounding (false reject -> WCG fallback, false accept ->
                                        % possibly wrong centroid). Cost: 0.56% more rejections. params_for_precision.m
p.centroid.gfSolverRule      = 'lm';     % Levenberg-Marquardt; [Wan] Sec. 2.2, ref. [18]
p.centroid.gfInitGuessRule   = 'wcg';    % centre from wcg, A = brightest pixel
p.centroid.gf_tol_px         = 1e-6;     % stop when the centroid step is below this
p.centroid.gf_tol_px_single  = 1e-4;     % DECIDED 2026-12-03 (Stage 7): single build. 1e-6 is ~2 ulp of a single at
                                         % x ~ 4 -> GF needed 8.1 -> 15.2 iterations; 1e-4 px is ~100x below the best
                                         % RMS (0.0098 px). To be confirmed by the 'single tuned' arm.
p.centroid.gf_max_iter       = 50;       % runaway guard (typical: 4-13 iterations)
p.centroid.gf_lambda0        = 1e-3;     % starting LM damping
p.centroid.gf_lambda_factor  = 10;       % damping divided / multiplied by this per step
p.centroid.gf_sigma0_px      = 1;        % starting width guess (processor doesn't know sigma)
p.centroid.negPixelRule      = 'clip';    % decided: negative pixels set to 0 (required by WCG and GF)

%% Supervisor (Option A: estimate SNR first, then choose one method)
% Thresholds marked "tune" are chosen on p.sim.tuning_seed only; results are reported on p.sim.test_seed.
p.supervisor.snrEstRule       = 'box3';   % 'peak' or 'box3' (estimate_snr_roi)
% FROZEN 2026-12-02 per update rate (experiments/tune_rate_budget.m, tuning seed, equal-weighted
% settings, board-measured costs incl. supervisor overhead): best score that fits the per-star budget.
%   rate | design            | snr_switch | sigma_switch | score | avg cycles/star (budget)
%   1 Hz | B: low SNR -> GF  |     10     |     0.9      | 1.097 | 247,667 (249,381) 99%
%   5 Hz | A: low SNR -> WCG |     10     |     1.0      | 1.110 |  28,577 ( 49,876) 57%
%  10 Hz | A: low SNR -> WCG |      0     |     0.8      | 1.183 |  23,014 ( 24,938) 92%
% 1 Hz Design B is the user's choice (most accurate that fits on average). Limitation to state:
% ~1% margin, costliest setting 1.48M cycles, and a real sky (more faint stars -> more GF) raises
% its average cost; Design A at 1 Hz would score 1.110 at ~11% of the budget.
% Baseline = 1 Hz (p.proc.update_rate_Hz). Other rates: p = supervisor_for_rate(p, rate).
p.supervisor.snr_switch       = 10;       % tuned (1 Hz); estimated SNR below which the low-SNR method is used
p.supervisor.sigma_switch_px  = 0.9;      % tuned (1 Hz); estimated width above which WCG is used
p.supervisor.lowSnrMethodRule = 'gauss_fit_std';   % tuned (1 Hz): Design B; 'wcg' = Design A
% Per-rate table (plain arrays/char, so p stays valid for code generation):
p.supervisor.perRate.rate_Hz         = [1    5    10];
p.supervisor.perRate.design          = 'BAA';            % B = low SNR -> GF, A = low SNR -> WCG
p.supervisor.perRate.snr_switch      = [10   10   0];
p.supervisor.perRate.sigma_switch_px = [0.9  1.0  0.8];
p.supervisor.saturation_DN    = p.sensor.adc_max_DN;  % raw code treated as saturated (check_saturation)
p.supervisor.outlierRule      = 'basic';  % 'basic' (status, NaN, off-centre) or 'full' (+ sigma, pixels)
p.supervisor.centre_tol_px    = 1;        % max distance of an accepted centroid from the ROI centre
p.supervisor.valid_px_min     = 5;        % min Fast GF pixels to accept its result; [Wan] Sec. 3.2
p.supervisor.sigma_range_px   = [0.3 2.5];  % plausible fitted width in px (check_result 'full')

%% Metrics
p.metrics.errorRule          = 'both';  % RMS radial error (proposal) and mean Euclidean error ([Wan] Sec. 3.3)

%% Simulation
p.sim.n_trials               = 10000; % Monte Carlo trials per setting; [Wan] Sec. 3.3
p.sim.seed                   = 123;   % base seed, fixed for reproducibility
% Per-setting seed = base seed + setting index, so any setting can be rerun alone.
p.sim.tuning_seed            = 1000;  % seed set used ONLY to tune supervisor thresholds
p.sim.test_seed              = 2000;  % separate seed set used to report every result (never tune on it)

%% Processor
p.proc.coreRule              = 'NUCLEO-F767ZI (STM32F767ZI, Cortex-M7, double-precision FPU)';
p.proc.clock_MHz             = 216;   % STM32F767ZI product page (ST); 2 MB flash, 512 KB SRAM
p.proc.update_rate_Hz        = 1;     % default; frame period = 1000/rate ms. 1 Hz so the
                                      % 100 ms exposure fits; 1, 5 and 10 Hz are swept in params_sweeps.
% ---- Measured on the board (DWT cycle counter, 2026-11-30 / 12-02) -------------------
% Build: MATLAB Coder 26.1 C, STM32CubeIDE GCC -O2, -mfpu=fpv5-d16 -mfloat-abi=hard,
% I/D cache on, 216 MHz. Raw data: results/board/ops_cycles.csv, method_cycles.csv,
% linalg_cycles.csv. Build-to-build noise ~0.5-1% (code layout).
% Op latency: one op in a dependent chain (cycles), loop baseline removed.
p.proc.cyclesPerOp           = struct('add', 4, 'mul', 7, 'div', 32, 'sqrt', 40, ...
                                      'exp', 131, 'log', 156, 'cmp', 3);   % double; cmp = fmax
p.proc.cyclesPerOpSingle     = struct('add', 3, 'mul', 3, 'div', 18, 'sqrt', 22, ...
                                      'exp', 96, 'log', 90, 'cmp', 3);     % single (Stage 7)
% Cost per pixel of one pass over the 7x7 ROI, loads/stores/loop included (cycles).
% Rule that fits all four: ~5 (load/store/loop) + op latencies. op_counts needs this term:
% arithmetic-only predicted cg at -44%; with passes +1.1% (cg), -0.3% (wcg, predicted before the run).
p.proc.cyclesPerPass         = struct('sum', 5.1, 'mul', 13.1, 'coordMul', 15.1, 'clip', 8.1);  % double
p.proc.cyclesPerPassSingle   = struct('sum', 3.2, 'mul', 5.1);
% Measured cost per call of each centroider (cycles), 4 board ROIs, all match MATLAB.
%   cg, wcg      : data-independent
%   fast_gf      : fixed + perPixel * nPixels (pixels in the 2nd fit); least-squares fit, residuals <= 0.3%
%                  'normal' = redesign (5x5 Cholesky), 'qr' = as written (rank SVD + pivoted QR)
%   gauss_fit_std: fixed + perIter * iterations (incl. rejected steps); residuals <= 0.1%
p.proc.methodCycles.cg            = 2660;
p.proc.methodCycles.wcg           = 3100;
p.proc.methodCycles.fast_gf       = struct('fixed', 42131, 'perPixel', 716);    % 'normal'
p.proc.methodCycles.fast_gf_qr    = struct('fixed', 93057, 'perPixel', 3029);   % as written
p.proc.methodCycles.gauss_fit_std = struct('fixed', 18084, 'perIter', 74066);
% Supervisor overhead = supervisor - chosen method (same build): estimate_snr_roi (SNR + width
% moments, most of it) + check_saturation + check_result. Paid by EVERY star.
p.proc.methodCycles.supervisor    = struct('overheadFastGF', 8400, 'overheadWCG', 9700);

%% Timing
% Stars per frame, [Wei] Eq. 10: N_star = 6.57 * e^(1.08 Mv) * (1 - cos(A / sqrt(pi))) / 2
% A in degrees here (cosd). Static sensor, consistent with the stationary spot model.
p.timing.stars_per_frame     = 6.57 * exp(1.08 * p.detect.mv_limit) ...
                               * (1 - cosd(p.optics.fov_deg / sqrt(pi))) / 2;  % ~430
% Mv depends on exposure, so recompute N_star for each update rate's exposure.
% Sensitivity check: ~33 stars at Mv ~ 6.3 ([Wei] Fig. 4a-b, 1 deg/s), see params_sweeps.
p.timing.cpu_share           = 0.5;   % fraction of CPU time allowed for centroiding (0 to 1); assumed
p.timing.budget_cycles       = (1 / p.proc.update_rate_Hz) * p.timing.cpu_share ...
                               * p.proc.clock_MHz * 1e6 / p.timing.stars_per_frame;  % per centroid
% Computed (eta = 0.113): Mv ~ 8.67 and N_star ~ 430.
% At 216 MHz and 50% CPU: ~250 k / 50 k / 25 k cycles per star at 1 / 5 / 10 Hz.
% (With eta = 0.0831 it was Mv ~ 8.34, N_star ~ 302.)
end