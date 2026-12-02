function s = params_sweeps()
% PARAMS_SWEEPS  Values to vary in each experiment.
%
% Reference tags ([Wei], [Wan], ...) are listed at the top of params_baseline.

%% Objective 2: accuracy vs SNR and PSF shape (main sweep)
s.snr.signal_e             = [1000 2000 5000 10000 20000 25000];   % total signal levels (e-)
% Fully unsaturated for every sigma: top level capped at 25,000 because sigma = 0.5 px
% saturates at ~28,700 e- (10-bit ADC, 10 DN black level).
% Detection limit is ~1,790 e- ([Wei] Eq. 9 with eta = 0.113, see params_baseline), so
% S = 1,000 is below the detection threshold: a stress case. S = 2,000 is just above it.
% Expect Fast GF failures at S = 1,000; record the failure rate.
% Magnitude labels ([Wei] Eq. 2, 100 ms): 25,000 e- ~ 5.8, 5,000 e- ~ 7.6, 1,000 e- ~ 9.3.
s.psf.sigma_px             = [0.5 0.7 1.0 1.5];                    % PSF widths; [Wan] Sec. 3.3.2 (0.5-2 range)
s.psf.modelRule            = {'gaussian', 'moffat', 'airy'};       % [Wan] Eq. 22; [Trujillo] Eq. A1; [Nahlik]
s.psf.moffat_beta          = [1.5 2.5 5];                          % [Trujillo]
% Moffat is expanded by beta: 5 shapes (Gaussian, Moffat x3, Airy)
% -> 6 signals x 4 widths x 5 shapes = 120 settings.

%% Update rates (project framework: at least three)
s.timing.update_rate_Hz    = [1 5 10];                             % frame period = 1000 / rate ms
s.timing.exposure_ms       = [100 100 100];                        % DECIDED 2026-12-02: 100 ms at every rate. At 10 Hz the
                                                                   % exposure fills the frame; the CMV4000's interleaved readout
                                                                   % (read frame n while exposing n+1, [CMV4000] datasheet) allows it.
                                                                   % Keeps S, N_star ~433 and the Phase B budgets/thresholds valid.
                                                                   % (was: decision; one per rate, must fit the frame
                                                                   % period minus readout (100 ms fills the 10 Hz frame)
% Recompute Mv ([Wei] Eq. 9) and N_star ([Wei] Eq. 10) for each exposure; shorter exposures
% detect fewer stars, which partly relaxes the faster-rate budget.
s.timing.stars_per_frame_check = 33;                               % sensitivity check: Mv ~ 6.3 at 1 deg/s,
                                                                   % [Wei] Fig. 4a-b; report deadline margins at both

%% Disturbance: raised background (stray light)
% Goal: show where CG collapses and where GF / Fast GF deteriorate under raised noise.
% Background defined relative to the noise floor (sigma_0 = noise_floor_e, [Wei] Eq. 7):
%   B = (k^2 - 1) * sigma_0^2,  so total background noise = k * sigma_0
% k = 1 is the baseline (B = 0).
s.bg.k_range               = [1.0 2.5];                            % decided range of k
s.bg.k                     = [1.0 1.5 2.0 2.5];                    % DECIDED 2026-12-02: discrete k steps within k_range
s.bg.signal_max_e          = 10000;                                % decided; S <= 10,000 keeps k = 2.5 unsaturated for every sigma
s.bg.signal_e              = [2000 5000 10000];                    % DECIDED 2026-12-02 (<= signal_max_e); 2,000 is just above detection
% At k = 2.5 (B ~ 7,460 e-), the 10-bit ADC (10 DN black level, 3-sigma margin) saturates
% above S ~ 11,800 at sigma = 0.5 and ~19,900 at sigma = 0.7.

%% Abnormal: saturation scenario
s.sat.sigma_px             = 0.7;                                  % decided
s.sat.signal_e             = 50000;                                % decided (~magnitude 5.0, [Wei] Eq. 2)
s.sat.positionRule         = 'uniform';                            % DECIDED 2026-12-02: random within the pixel (realistic);
                                                                   % report the saturated subset (nSat > 0, ~11%) separately.
                                                                   % (options were 'centre' (star fixed at the pixel centre)
                                                                   % or 'uniform' (random within the pixel)
% At S = 50,000 with uniform positions only ~11% of trials saturate (10-bit ADC);
% every position saturates above ~74,600 e-. A centred star hides CG's S-curve.
% GF and Fast GF exclude saturated pixels before fitting: [Wan] Sec. 2.4 step 1, Sec. 3.3.4.

%% Abnormal: other faults
s.fault.hot_pixel_e        = 13500;                                % DECIDED 2026-12-02: full well; one pixel, random position
s.fault.hot_pixel_positionRule = 'outside3x3';                     % outside the central 3x3 (a hit on the star itself is a different case)
s.fault.edge_offset_px     = 1.5;                                  % DECIDED 2026-12-02: star 1.5 px from the ROI centre (x), plus the
                                                                   % usual uniform sub-pixel position. Beyond centre_tol_px = 1, so the
                                                                   % supervisor's check_result rejects mis-centred results: report how
                                                                   % often, and each single method's truncation error.

%% Objective 4: precision study
s.precision.formatRule     = {'double', 'single', 'fixed'};        % double first: it is the reference
s.precision.fixed_point_Q  = [16 8; 16 12; 32 16; 32 24];          % [word length, fraction length] pairs
% Expect Q16.12 (range ~ +/-8) to overflow in the least-squares sums ([Wan] Eq. 5-12): a finding, not a bug.

%% Optional extra sweeps
s.noise.read_noise_e       = [];
s.sensor.roi_size_px       = [];
end