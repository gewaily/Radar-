%% validate_full_radar_standalone.m
% =========================================================================
% STANDALONE SHAREABLE VERSION (Single .m file - ready to send to team!)
% Includes ALL custom radar & impairment functions inline as local functions.
% No extra folders, no path setup, and immune to .slx shadowing conflicts.
% Note: custom_targets_selected_sl includes the team's 3-point log-parabolic
%       Hann scalloping-loss compensation (matching GitHub Frame.m/system.slx),
%       and detection_table_sl includes the G_coh^2 RCS scaling fix.
% Required MathWorks Toolboxes:
%   Radar Toolbox / Phased Array System Toolbox, Communications Toolbox,
%   Fixed-Point Designer (for fi() ADC comparison).
% =========================================================================
% =========================================================================
% UNIFIED MASTER VALIDATION SCRIPT: Custom 77 GHz FMCW Radar Digital Twin
% vs. Official MathWorks Toolboxes (Radar, Phased Array, Comm., Fixed-Point)
% =========================================================================
% Compares EVERYTHING in one single Run (4-target scenario from GitHub):
%   PART A — Core Radar DSP & Physics (Clean Baseline):
%     - Figure 1: Side-by-side 2D Range-Doppler Map (Custom vs. MATLAB)
%     - Figure 2: 1D Range Cut, Doppler Cut & ULA Angle Estimation (DOA)
%     - Figure 3: Received Power (1/R^4 Radar Eq.) & Estimated RCS
%   PART B — All 5 RF/Analog Impairments:
%     - Figure 4: AWGN (noise_f vs awgn), IQ Imbalance (vs iqimbal),
%                 VCO Phase Noise (vs comm.PhaseNoise)
%     - Figure 5: ADC Quantization SQNR (imp_adc vs fi) &
%                 FMCW Mutual Interference (imp_interference vs Down-Chirp)
%
% Saves all 5 figures (300 DPI PNG) to ./validation_outputs/ next to this file.

clear; close all; clc;

%% 0. Output Folder (100% Standalone - Zero External File Dependencies!)
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;
end
valDir = fullfile(scriptDir, 'validation_outputs');
if ~exist(valDir, 'dir')
    mkdir(valDir);
end

%% 1. Shared 77 GHz Automotive FMCW Parameters & 4-Target Scenario
p  = custom_radar_params(1);
Pt = 0.1;                     % Transmit power [W]
Gt = 10;                      % TX antenna gain [linear] = 10 dB
Gr = 10;                      % RX antenna gain [linear] = 10 dB
C  = Pt * Gt * Gr * (p.lambda^2) / ((4 * pi)^3);

% 4-target scenario from GitHub radar_params.m, sorted by Range [R(m), v(m/s), angle(deg)]
T_true = sortrows([29,  10,   0;
                   65, -12,  20;
                   90,   5, -35;
                   60,  10,  60], 1);
sigma_true = [10; 10; 10; 10];   % Passenger cars: RCS = 10 m^2
numT       = size(T_true, 1);

fprintf('==========================================================================\n');
fprintf('  FULL 77 GHz FMCW RADAR VALIDATION: Custom Digital Twin vs. MATLAB\n');
fprintf('==========================================================================\n');
fprintf('Theoretical Specs: dR = %.2f m | vmax = +/-%.2f m/s | dv = %.3f m/s\n', ...
    p.res, p.vmax, p.lambda / (2 * p.Nc * p.Tc));
fprintf('--------------------------------------------------------------------------\n');

%% ========================================================================
%  PART A: RANGE-DOPPLER MAP, ANGLE ESTIMATION (DOA), POWER & RCS
% =========================================================================

%% A1. Custom Digital Twin Run
T_pad = zeros(10, 3); T_pad(1:numT, :) = T_true;
S_pad = zeros(10, 1); S_pad(1:numT)    = sigma_true;

x_custom = custom_gen_rd_data_sl(T_pad, S_pad, numT, C, p);
[RD_custom, RD_dB_custom, r_custom, v_custom, Xdop_custom] = custom_range_doppler_sl(x_custom, p);

cfar_custom = false(p.Ns, p.Nc, p.Nrx);
for a = 1:p.Nrx
    m = RD_custom(:, :, a);
    cfar_custom(:, :, a) = (m > 0.03 * max(m(:)));
end
[rows_c, cols_c, pw_c, n_c] = custom_targets_selected_sl(cfar_custom, Xdop_custom, r_custom, v_custom);
angles_c = custom_angle_estimate_sl(Xdop_custom, rows_c, cols_c, n_c);
dets_c   = custom_detection_table_sl(rows_c, cols_c, angles_c, pw_c, n_c, r_custom, v_custom, C);

%% A2. Official MathWorks Radar Toolbox / Phased Array System Toolbox Run
fs_rf = p.B;                               % 300 MHz RF complex baseband rate
Ns_rf = round(p.Tr * fs_rf);               % 12,000 samples per 40 us chirp

waveform = phased.FMCWWaveform( ...
    'SampleRate', fs_rf, 'SweepTime', p.Tr, 'SweepBandwidth', p.B, ...
    'SweepDirection', 'Up', 'SweepInterval', 'Positive', ...
    'OutputFormat', 'Sweeps', 'NumSweeps', 1);

tx        = phased.Transmitter('PeakPower', Pt, 'Gain', 10*log10(Gt));
rx_preamp = phased.ReceiverPreamp('Gain', 10*log10(Gr), 'NoiseMethod', 'Noise power', 'NoisePower', 0);
rx_array  = phased.ULA('NumElements', p.Nrx, 'ElementSpacing', p.d);
collector = phased.Collector('Sensor', rx_array, 'OperatingFrequency', p.fc);
channel   = phased.FreeSpace('PropagationSpeed', p.c, 'OperatingFrequency', p.fc, ...
    'SampleRate', fs_rf, 'TwoWayPropagation', true);

radar_pos = [0; 0; 0]; radar_vel = [0; 0; 0];
tx_sig    = tx(waveform());
t_if      = (0:(p.Ns - 1)).' / p.fs;
t_rf      = (0:(Ns_rf - 1)).' / fs_rf;

x_mw = complex(zeros(p.Ns, p.Nc, p.Nrx));
for k = 1:numT
    R0    = T_true(k, 1);
    v_app = T_true(k, 2);
    ang   = T_true(k, 3);

    tgt_obj = phased.RadarTarget('MeanRCS', sigma_true(k), ...
        'PropagationSpeed', p.c, 'OperatingFrequency', p.fc);
    u_dir   = [cosd(ang); sind(ang); 0];
    tgt_vel = -v_app * u_dir;

    for m = 1:p.Nc
        t_slow  = (m - 1) * p.Tc;
        tgt_pos = (R0 - v_app * t_slow) * u_dir;
        sig_prop    = channel(tx_sig, radar_pos, tgt_pos, radar_vel, tgt_vel);
        sig_refl    = tgt_obj(sig_prop);
        sig_rx      = rx_preamp(collector(sig_refl, [ang; 0]));
        sig_dechirp = dechirp(sig_rx, tx_sig);
        for a = 1:p.Nrx
            x_mw(:, m, a) = x_mw(:, m, a) + interp1(t_rf, sig_dechirp(:, a), t_if, 'linear', 0);
        end
    end
end

% Official MathWorks 2D Range-Doppler Processor
rd_resp = phased.RangeDopplerResponse( ...
    'RangeMethod', 'FFT', 'PropagationSpeed', p.c, 'SampleRate', p.fs, ...
    'SweepSlope', p.S, 'DechirpInput', false, ...
    'RangeFFTLengthSource', 'Property', 'RangeFFTLength', p.Ns, 'RangeWindow', 'Hann', ...
    'DopplerOutput', 'Speed', 'OperatingFrequency', p.fc, ...
    'PRFSource', 'Property', 'PRF', 1 / p.Tc, ...
    'DopplerFFTLengthSource', 'Property', 'DopplerFFTLength', p.Nc, 'DopplerWindow', 'Hann');

Xdop_mw_raw = complex(zeros(p.Ns, p.Nc, p.Nrx));
for a = 1:p.Nrx
    [resp_a, ~, v_mw] = rd_resp(x_mw(:, :, a));
    Xdop_mw_raw(:, :, a) = resp_a;
end

% Restore complex I/Q range axis [0, 127.9 m) via ifftshift
Xdop_mw  = ifftshift(Xdop_mw_raw, 1);
r_mw_pos = (0:(p.Ns - 1)).' * (p.fs / p.Ns) * (p.c / (2 * p.S));
G_coh    = sum(hann(p.Ns)) * sum(hann(p.Nc));
RD_mw    = abs(Xdop_mw) / G_coh;
RD1_mw   = RD_mw(:, :, 1);
RD_dB_mw = 20 * log10(RD1_mw / (max(RD1_mw(:)) + eps) + eps);

% Official MathWorks 2D CA-CFAR + BeamscanEstimator
cfar2D = phased.CFARDetector2D('Method', 'CA', 'GuardBandSize', [4 4], ...
    'TrainingBandSize', [8 6], 'ThresholdFactor', 'Auto', 'ProbabilityFalseAlarm', 1e-6);

rng(42);
P_mw = mean(abs(Xdop_mw).^2, 3) + (1e-16 * G_coh^2) * abs(randn(p.Ns, p.Nc) + 1j*randn(p.Ns, p.Nc)).^2 / 2;
[Nr_mw, Nd_mw] = size(P_mw);
guard_train = [12 10];
[cut_r, cut_c] = ndgrid((guard_train(1)+1):(Nr_mw-guard_train(1)), ...
                        (guard_train(2)+1):(Nd_mw-guard_train(2)));
cut_idx = [cut_r(:).'; cut_c(:).'];
det_vec = cfar2D(P_mw, cut_idx);

cfar_mask_mw = false(Nr_mw, Nd_mw);
cfar_mask_mw(sub2ind([Nr_mw, Nd_mw], cut_idx(1, det_vec), cut_idx(2, det_vec))) = true;

[dr, dc] = find(cfar_mask_mw);
[~, ord] = sort(P_mw(cfar_mask_mw), 'descend');

beamscan = phased.BeamscanEstimator('SensorArray', rx_array, ...
    'OperatingFrequency', p.fc, 'ScanAngles', -90:0.5:90, 'DOAOutputPort', true, 'NumSignals', 1);

dets_mw = zeros(numT, 5);
n_mw = 0;
for i = 1:numel(ord)
    rr = dr(ord(i)); cc = dc(ord(i));
    cand_r = r_mw_pos(rr); cand_v = v_mw(cc);
    if cand_r < 5, continue; end
    is_dup = false;
    for u = 1:n_mw
        if abs(dets_mw(u, 1) - cand_r) < 2.0 && abs(dets_mw(u, 2) - cand_v) < 2.0
            is_dup = true; break;
        end
    end
    if ~is_dup && n_mw < numT
        n_mw = n_mw + 1;
        v_ant = reshape(Xdop_mw(rr, cc, :), 1, p.Nrx);
        [~, est_ang] = beamscan(conj(v_ant));
        % Apply the same 3-point log-parabolic Hann scalloping compensation
        % as the updated GitHub code for an apples-to-apples RCS comparison
        amp_mw = sqrt(P_mw);
        dd_mw  = hann_subbin_offset(amp_mw(rr, mod(cc-2, Nd_mw)+1), amp_mw(rr, cc), amp_mw(rr, mod(cc, Nd_mw)+1));
        if rr > 1 && rr < Nr_mw
            dr_mw = hann_subbin_offset(amp_mw(rr-1, cc), amp_mw(rr, cc), amp_mw(rr+1, cc));
        else
            dr_mw = 0;
        end
        hl_mw = hann_scallop_gain(dd_mw) * hann_scallop_gain(dr_mw);
        Pr_mw = (mean(abs(v_ant).^2) / (G_coh^2)) / (hl_mw^2);
        dets_mw(n_mw, :) = [cand_r, cand_v, est_ang, Pr_mw, Pr_mw * (cand_r^4) / C];
    end
end

dets_c_valid  = sortrows(dets_c(1:n_c, :), 1);
dets_mw_valid = sortrows(dets_mw(1:n_mw, :), 1);

fprintf('\n[PART A] Core Radar Comparison (4 Targets: Range, Velocity, Angle, Power, RCS)\n');
fprintf('%-9s | %-11s | %-12s | %-11s | %-12s | %-9s\n', ...
    'Target', 'Range [m]', 'Vel [m/s]', 'Angle [deg]', 'Power [dBm]', 'RCS [m^2]');
fprintf('%s\n', repmat('-', 1, 78));
for k = 1:numT
    Pr_true_dBm = 10*log10((C * sigma_true(k) / T_true(k,1)^4) * 1e3);
    Pr_c_dBm_k  = 10*log10(dets_c_valid(k,4)  * 1e3);
    Pr_mw_dBm_k = 10*log10(dets_mw_valid(k,4) * 1e3);
    fprintf('T%d True   | %11.2f | %+12.2f | %+11.2f | %12.2f | %9.2f\n', ...
        k, T_true(k,1), T_true(k,2), T_true(k,3), Pr_true_dBm, sigma_true(k));
    fprintf('T%d Custom | %11.2f | %+12.2f | %+11.2f | %12.2f | %9.2f\n', ...
        k, dets_c_valid(k,1), dets_c_valid(k,2), dets_c_valid(k,3), Pr_c_dBm_k, dets_c_valid(k,5));
    fprintf('T%d MATLAB | %11.2f | %+12.2f | %+11.2f | %12.2f | %9.2f\n', ...
        k, dets_mw_valid(k,1), dets_mw_valid(k,2), dets_mw_valid(k,3), Pr_mw_dBm_k, dets_mw_valid(k,5));
    fprintf('  |Diff|  | %11.3f | %12.3f | %11.3f | %12.2f | %9.2f\n', ...
        abs(dets_c_valid(k,1) - dets_mw_valid(k,1)), ...
        abs(dets_c_valid(k,2) - dets_mw_valid(k,2)), ...
        abs(dets_c_valid(k,3) - dets_mw_valid(k,3)), ...
        abs(Pr_c_dBm_k - Pr_mw_dBm_k), ...
        abs(dets_c_valid(k,5) - dets_mw_valid(k,5)));
    fprintf('%s\n', repmat('-', 1, 78));
end

%% ========================================================================
%  PART B: ALL 5 RF / ANALOG IMPAIRMENTS VALIDATION
% =========================================================================
fprintf('\n[PART B] RF/Analog Impairments Validation (Custom vs. MathWorks Toolboxes)\n');
[~, d1_idx] = min(abs(v_custom - T_true(1, 2)));
[~, r1_idx] = min(abs(r_custom - T_true(1, 1)));
peak_clean  = RD_custom(r1_idx, d1_idx, 1);
get_rcut_dB = @(x_in) get_range_cut_dB(x_in, p, d1_idx, peak_clean);
get_nf_dB   = @(rcut) median(rcut(r_custom > 95 & r_custom < 120));

% B1. AWGN Thermal Noise (SNR = 0 dB)
rng(10);
x_awgn_cust = complex(zeros(size(x_custom)));
for a = 1:p.Nrx, x_awgn_cust(:, :, a) = custom_noise_f(x_custom(:, :, a), 0); end
rng(10);
x_awgn_mw = complex(zeros(size(x_custom)));
for a = 1:p.Nrx, x_awgn_mw(:, :, a) = awgn(x_custom(:, :, a), 0, 'measured'); end
rc_awgn_c = get_rcut_dB(x_awgn_cust); rc_awgn_mw = get_rcut_dB(x_awgn_mw);
nf_awgn_c = get_nf_dB(rc_awgn_c);     nf_awgn_mw = get_nf_dB(rc_awgn_mw);
fprintf('[1] AWGN (0 dB)        | Noise Floor: Custom = %6.2f dB | MATLAB awgn = %6.2f dB | Diff = %.2f dB\n', ...
    nf_awgn_c, nf_awgn_mw, abs(nf_awgn_c - nf_awgn_mw));

% B2. IQ Imbalance (g = 1.15, eps = 10 deg)
g_val = 1.15; amp_dB = 20*log10(g_val); ph_deg = 10; eps_rad = deg2rad(ph_deg);
T1_pad = zeros(10, 3); T1_pad(1, :) = T_true(1, :);
S1_pad = zeros(10, 1); S1_pad(1)    = 10;
x_t1   = custom_gen_rd_data_sl(T1_pad, S1_pad, 1, C, p);
x_iq_cust = custom_imp_IQ_imbalance(x_t1, g_val, eps_rad);
x_iq_mw   = iqimbal(x_t1(:, :, 1), amp_dB, ph_deg);
wr = hann(p.Ns);
spec_iq_c_dB  = 20*log10(abs(fftshift(fft(x_iq_cust(:, 1, 1) .* wr, p.Ns))) / max(abs(fft(x_iq_cust(:, 1, 1) .* wr, p.Ns))) + 1e-12);
spec_iq_mw_dB = 20*log10(abs(fftshift(fft(x_iq_mw(:, 1)      .* wr, p.Ns))) / max(abs(fft(x_iq_mw(:, 1)      .* wr, p.Ns))) + 1e-12);
r_signed = (-p.Ns/2 : p.Ns/2 - 1).' * (p.fs / p.Ns) * (p.c / (2 * p.S));
irr_c  = -max(spec_iq_c_dB(r_signed < -15 & r_signed > -45));
irr_mw = -max(spec_iq_mw_dB(r_signed < -15 & r_signed > -45));
fprintf('[2] IQ Imbalance       | IRR:         Custom = %6.2f dB | MATLAB iqim = %6.2f dB | Diff = %.2f dB\n', ...
    irr_c, irr_mw, abs(irr_c - irr_mw));

% B3. VCO Phase Noise (sigma = 0.03 rad/sample)
rng(20);
sigma_pn  = 0.03;
x_pn_cust = custom_imp_phase_noise(x_t1, sigma_pn);
f_off_vec = [10e3, 100e3, 1e6];
L_dBc_Hz  = 10 * log10(0.5 * (sigma_pn^2 * p.fs) ./ ((2 * pi * f_off_vec).^2)); % SSB = 0.5 * S_phi
pn_obj    = comm.PhaseNoise('Level', L_dBc_Hz, 'FrequencyOffset', f_off_vec, 'SampleRate', p.fs);
rng(20);
x_pn_mw = complex(zeros(size(x_t1)));
for m = 1:p.Nc
    reset(pn_obj);
    unit_pn = pn_obj(ones(p.Ns, 1));
    for a = 1:p.Nrx, x_pn_mw(:, m, a) = x_t1(:, m, a) .* unit_pn; end
end
rc_pn_c = get_rcut_dB(x_pn_cust); rc_pn_mw = get_rcut_dB(x_pn_mw);
nf_pn_c = get_nf_dB(rc_pn_c);     nf_pn_mw = get_nf_dB(rc_pn_mw);
fprintf('[3] Phase Noise        | Skirt Floor: Custom = %6.2f dB | MATLAB PhN  = %6.2f dB | Diff = %.2f dB\n', ...
    nf_pn_c, nf_pn_mw, abs(nf_pn_c - nf_pn_mw));

% B4. ADC Quantization SQNR Sweep (4..16 bits)
x_norm = x_custom / (1.05 * max(abs([real(x_custom(:)); imag(x_custom(:))])));
bits_vec = [4, 6, 8, 10, 12, 16];
sqnr_cust = zeros(size(bits_vec)); sqnr_mw = zeros(size(bits_vec)); sqnr_theory = zeros(size(bits_vec));
sig_pow_norm = mean(abs(x_norm(:)).^2);
crest_dB = 10 * log10(1^2 / (sig_pow_norm / 2));
for idx = 1:numel(bits_vec)
    nb = bits_vec(idx);
    y_c = custom_imp_adc(x_norm, nb, 1.0);
    sqnr_cust(idx) = 10 * log10(sig_pow_norm / mean(abs(y_c(:) - x_norm(:)).^2));
    y_mw = complex(double(fi(real(x_norm), 1, nb, nb-1, 'RoundingMethod', 'Nearest', 'OverflowAction', 'Saturate')), ...
                   double(fi(imag(x_norm), 1, nb, nb-1, 'RoundingMethod', 'Nearest', 'OverflowAction', 'Saturate')));
    sqnr_mw(idx) = 10 * log10(sig_pow_norm / mean(abs(y_mw(:) - x_norm(:)).^2));
    sqnr_theory(idx) = 6.0206 * nb + 4.7712 - crest_dB;
end
fprintf('[4] ADC Quant (8-bit)  | SQNR:        Custom = %6.2f dB | MATLAB fi   = %6.2f dB | Diff = %.2f dB\n', ...
    sqnr_cust(3), sqnr_mw(3), abs(sqnr_cust(3) - sqnr_mw(3)));

% B5. FMCW Mutual Interference (SIR = 0 dB, opposite-slope chirp)
rng(30);
x_int_cust = custom_imp_interference(x_custom, 0, -p.S, 5000, p);
wf_up   = phased.FMCWWaveform('SampleRate', fs_rf, 'SweepTime', p.Tr, 'SweepBandwidth', p.B, 'SweepDirection', 'Up',   'SweepInterval', 'Positive');
wf_down = phased.FMCWWaveform('SampleRate', fs_rf, 'SweepTime', p.Tr, 'SweepBandwidth', p.B, 'SweepDirection', 'Down', 'SweepInterval', 'Positive');
mix_int_rf = dechirp(wf_down(), wf_up());
Mix_F = fft(mix_int_rf);
f_rf  = (0:Ns_rf-1).' * (fs_rf / Ns_rf); f_rf(f_rf >= fs_rf/2) = f_rf(f_rf >= fs_rf/2) - fs_rf;
Mix_F(abs(f_rf) > p.fs/2) = 0;
burst_mw = interp1(t_rf, ifft(Mix_F), t_if, 'linear', 0);
burst_mw = burst_mw * sqrt(mean(abs(x_custom(:)).^2) / mean(abs(burst_mw).^2));
rng(30);
x_int_mw = x_custom;
for m = 1:p.Nc
    b_sh = circshift(burst_mw, round(mod((m - 1) * 0.37 * p.Ns, p.Ns) - 0.5 * p.Ns)) * exp(1j * 2 * pi * rand());
    for a = 1:p.Nrx, x_int_mw(:, m, a) = x_int_mw(:, m, a) + b_sh; end
end
rc_int_c = get_rcut_dB(x_int_cust); rc_int_mw = get_rcut_dB(x_int_mw);
nf_int_c = get_nf_dB(rc_int_c);     nf_int_mw = get_nf_dB(rc_int_mw);
fprintf('[5] FMCW Interf (0 dB) | Noise Floor: Custom = %6.2f dB | MATLAB DnCh = %6.2f dB | Diff = %.2f dB\n', ...
    nf_int_c, nf_int_mw, abs(nf_int_c - nf_int_mw));
fprintf('==========================================================================\n');

%% ========================================================================
%  PLOTS (ALL 5 FIGURES POP UP VISIBLY + SAVED AT 300 DPI)
% =========================================================================

%% Figure 1: Side-by-Side 2D Range-Doppler Map (4 Targets)
f1 = figure('Name', 'Fig 1: 2D Range-Doppler Map', 'Visible', 'on', 'Color', 'w', 'Position', [60 120 1120 450]);
subplot(1, 2, 1);
imagesc(v_custom, r_custom, RD_dB_custom, [-60 0]); axis xy; ylim([0 115]); colormap('jet');
cb = colorbar; cb.Label.String = 'Normalized Power (dB)'; hold on;
plot(dets_c_valid(:,2), dets_c_valid(:,1), 'wo', 'MarkerSize', 10, 'LineWidth', 1.8);
xlabel('Velocity (m/s)', 'FontWeight', 'bold'); ylabel('Range (m)', 'FontWeight', 'bold');
title('Our Custom 77 GHz FMCW Digital Twin (4 Targets)', 'FontWeight', 'bold'); grid on;

subplot(1, 2, 2);
imagesc(v_mw, r_mw_pos, RD_dB_mw, [-60 0]); axis xy; ylim([0 115]); colormap('jet');
cb = colorbar; cb.Label.String = 'Normalized Power (dB)'; hold on;
plot(dets_mw_valid(:,2), dets_mw_valid(:,1), 'wo', 'MarkerSize', 10, 'LineWidth', 1.8);
xlabel('Velocity (m/s)', 'FontWeight', 'bold'); ylabel('Range (m)', 'FontWeight', 'bold');
title('MathWorks MATLAB Radar Toolbox (Reference)', 'FontWeight', 'bold'); grid on;
sgtitle('Figure 1: 2D Range-Doppler Map Validation (77 GHz, B = 300 MHz, 4 Targets)', 'FontSize', 13, 'FontWeight', 'bold');
exportgraphics(f1, fullfile(valDir, 'fig1_range_doppler_comparison.png'), 'Resolution', 300);

%% Figure 2: 1D Range Cut, Doppler Cut & Angle Estimation (DOA Beam Pattern)
f2 = figure('Name', 'Fig 2: Range, Doppler & Angle (DOA)', 'Visible', 'on', 'Color', 'w', 'Position', [80 100 1240 400]);

[~, d_idx_c]  = min(abs(v_custom - T_true(1,2)));
[~, d_idx_mw] = min(abs(v_mw     - T_true(1,2)));
rcut_c  = 20*log10(RD_custom(:, d_idx_c, 1) / max(RD_custom(:, d_idx_c, 1)) + 1e-12);
rcut_mw = 20*log10(RD_mw(:, d_idx_mw, 1)    / max(RD_mw(:, d_idx_mw, 1))    + 1e-12);

subplot(1, 3, 1);
plot(r_custom, rcut_c, 'b-', 'LineWidth', 1.8); hold on;
plot(r_mw_pos, rcut_mw, 'r--', 'LineWidth', 1.5);
xline(29, 'k:', 'LineWidth', 1.1); xline(60, 'k:', 'LineWidth', 1.1);
xlim([10 105]); ylim([-60 5]); grid on;
xlabel('Range (m)', 'FontWeight', 'bold'); ylabel('Normalized Magnitude (dB)', 'FontWeight', 'bold');
title('Range Profile Cut (v = +10 m/s: 29 m & 60 m)', 'FontWeight', 'bold');
legend('Custom Digital Twin', 'MATLAB Radar Toolbox', 'True Ranges', 'Location', 'southwest');

[~, r_idx_c]  = min(abs(r_custom - T_true(1,1)));
[~, r_idx_mw] = min(abs(r_mw_pos - T_true(1,1)));
dcut_c  = 20*log10(RD_custom(r_idx_c, :, 1) / max(RD_custom(r_idx_c, :, 1)) + 1e-12);
dcut_mw = 20*log10(RD_mw(r_idx_mw, :, 1)    / max(RD_mw(r_idx_mw, :, 1))    + 1e-12);

subplot(1, 3, 2);
plot(v_custom, dcut_c, 'b-', 'LineWidth', 1.8); hold on;
plot(v_mw, dcut_mw, 'r--', 'LineWidth', 1.5);
xline(T_true(1,2), 'k:', 'LineWidth', 1.2);
xlim([-20 20]); ylim([-60 5]); grid on;
xlabel('Velocity (m/s)', 'FontWeight', 'bold'); ylabel('Normalized Magnitude (dB)', 'FontWeight', 'bold');
title('Doppler Profile Cut (Target 1: +10 m/s)', 'FontWeight', 'bold');
legend('Custom Digital Twin', 'MATLAB Radar Toolbox', 'True Velocity', 'Location', 'southwest');

% Angle Spectrum Overlay for Target 3 (65 m, +20 deg) & Target 2 (60 m, +60 deg)
Nang = 64;
ang_axis_c = asind(2 * (-Nang/2 : Nang/2 - 1).' / Nang);
[~, r3_c]  = min(abs(r_custom - 65)); [~, d3_c]  = min(abs(v_custom - (-12)));
[~, r3_mw] = min(abs(r_mw_pos - 65)); [~, d3_mw] = min(abs(v_mw     - (-12)));
spec3_c  = abs(fftshift(fft(reshape(Xdop_custom(r3_c, d3_c, :), 1, p.Nrx), Nang)));
spec3_c  = 20*log10(spec3_c / max(spec3_c) + 1e-12);
spec3_mw = beamscan(conj(reshape(Xdop_mw(r3_mw, d3_mw, :), 1, p.Nrx)));
spec3_mw = 20*log10(spec3_mw / max(spec3_mw) + 1e-12);

subplot(1, 3, 3);
plot(ang_axis_c, spec3_c, 'b-', 'LineWidth', 1.8); hold on;
plot(-90:0.5:90, spec3_mw, 'r--', 'LineWidth', 1.5);
xline(20, 'k:', 'LineWidth', 1.2);
xlim([-75 75]); ylim([-35 2]); grid on;
xlabel('Azimuth Angle (deg)', 'FontWeight', 'bold'); ylabel('Normalized Beam Pattern (dB)', 'FontWeight', 'bold');
title('Angle Estimation DOA (65 m, +20 deg, 4-RX ULA)', 'FontWeight', 'bold');
legend('Custom 64-pt Spatial FFT', 'MATLAB BeamscanEstimator', 'True Angle', 'Location', 'southwest');
sgtitle('Figure 2: Range, Doppler & Angle Estimation Validation', 'FontSize', 13, 'FontWeight', 'bold');
exportgraphics(f2, fullfile(valDir, 'fig2_profiles_and_angle_comparison.png'), 'Resolution', 300);

%% Figure 3: Received Power (1/R^4 Law) & Estimated RCS (4 Targets)
f3 = figure('Name', 'Fig 3: Power & RCS Validation', 'Visible', 'on', 'Color', 'w', 'Position', [100 80 1060 420]);
R_vec = linspace(20, 105, 200);
Pr_theory_dBm = 10*log10((C * 10 ./ (R_vec.^4)) * 1e3);
Pr_c_dBm  = 10*log10(dets_c_valid(:, 4) * 1e3);
Pr_mw_dBm = 10*log10(dets_mw_valid(:, 4) * 1e3);

subplot(1, 2, 1);
plot(R_vec, Pr_theory_dBm, 'k-', 'LineWidth', 1.8); hold on;
plot(dets_c_valid(:,1),  Pr_c_dBm,  'bo', 'MarkerSize', 9,  'LineWidth', 2);
plot(dets_mw_valid(:,1), Pr_mw_dBm, 'rx', 'MarkerSize', 10, 'LineWidth', 2);
grid on;
xlabel('Range (m)', 'FontWeight', 'bold'); ylabel('Received Power P_r (dBm)', 'FontWeight', 'bold');
title('Radar Range Equation Validation (1/R^4 Law)', 'FontWeight', 'bold');
legend('Analytical P_r = C\sigma/R^4', 'Custom Digital Twin', 'MATLAB Radar Toolbox', 'Location', 'northeast');

subplot(1, 2, 2);
b = bar([sigma_true, dets_c_valid(:, 5), dets_mw_valid(:, 5)]);
b(1).FaceColor = [0.25 0.25 0.25]; b(2).FaceColor = [0.15 0.45 0.85]; b(3).FaceColor = [0.85 0.25 0.20];
ylim([0 13]); grid on;
set(gca, 'XTickLabel', {'T1 (29m)', 'T2 (60m)', 'T3 (65m)', 'T4 (90m)'});
ylabel('Estimated RCS \sigma (m^2)', 'FontWeight', 'bold');
title('Estimated RCS Comparison (True \sigma = 10 m^2)', 'FontWeight', 'bold');
legend('Ground Truth', 'Custom Digital Twin', 'MATLAB Radar Toolbox', 'Location', 'northeast');
sgtitle('Figure 3: Physical Received Power & RCS Validation (4 Targets)', 'FontSize', 13, 'FontWeight', 'bold');
exportgraphics(f3, fullfile(valDir, 'fig3_power_and_rcs_validation.png'), 'Resolution', 300);

%% Figure 4: Impairments Part 1 (AWGN, IQ Imbalance, Phase Noise)
f4 = figure('Name', 'Fig 4: AWGN, IQ & Phase Noise', 'Visible', 'on', 'Color', 'w', 'Position', [60 60 1280 400]);
subplot(1, 3, 1);
plot(r_custom, rc_awgn_c, 'b-', 'LineWidth', 1.4); hold on;
plot(r_custom, rc_awgn_mw, 'r--', 'LineWidth', 1.2);
xlim([0 120]); ylim([-65 5]); grid on;
xlabel('Range (m)', 'FontWeight', 'bold'); ylabel('Normalized Magnitude (dB)', 'FontWeight', 'bold');
title('1. AWGN Thermal Noise (SNR = 0 dB)', 'FontWeight', 'bold');
legend('Custom noise\_f', 'MATLAB awgn()', 'Location', 'northeast');

subplot(1, 3, 2);
plot(r_signed, spec_iq_c_dB, 'b-', 'LineWidth', 1.6); hold on;
plot(r_signed, spec_iq_mw_dB, 'r--', 'LineWidth', 1.4);
xline(29, 'k:', 'LineWidth', 1.1); xline(-29, 'm:', 'LineWidth', 1.1);
xlim([-60 60]); ylim([-65 5]); grid on;
xlabel('Signed Range (m) [+Target / -Ghost]', 'FontWeight', 'bold'); ylabel('Normalized Magnitude (dB)', 'FontWeight', 'bold');
title(sprintf('2. IQ Imbalance (IRR: %.1f vs %.1f dB)', irr_c, irr_mw), 'FontWeight', 'bold');
legend('Custom imp\_IQ', 'MATLAB iqimbal()', 'True (+29m)', 'Ghost (-29m)', 'Location', 'south');

subplot(1, 3, 3);
plot(r_custom, rc_pn_c, 'b-', 'LineWidth', 1.4); hold on;
plot(r_custom, rc_pn_mw, 'r--', 'LineWidth', 1.2);
xlim([0 120]); ylim([-75 5]); grid on;
xlabel('Range (m)', 'FontWeight', 'bold'); ylabel('Normalized Magnitude (dB)', 'FontWeight', 'bold');
title('3. VCO Phase Noise (\sigma = 0.03 rad)', 'FontWeight', 'bold');
legend('Custom imp\_phase\_noise', 'MATLAB comm.PhaseNoise', 'Location', 'northeast');
sgtitle('Figure 4: RF Impairments Validation (AWGN, IQ Imbalance, Phase Noise)', 'FontSize', 13, 'FontWeight', 'bold');
exportgraphics(f4, fullfile(valDir, 'fig4_impairments_awgn_iq_pn.png'), 'Resolution', 300);

%% Figure 5: Impairments Part 2 (ADC Quantization & FMCW Interference)
f5 = figure('Name', 'Fig 5: ADC & FMCW Interference', 'Visible', 'on', 'Color', 'w', 'Position', [100 40 1100 420]);
subplot(1, 2, 1);
plot(bits_vec, sqnr_theory, 'k:',  'LineWidth', 1.8); hold on;
plot(bits_vec, sqnr_cust,   'bo-', 'LineWidth', 2.0, 'MarkerSize', 8);
plot(bits_vec, sqnr_mw,     'rx--','LineWidth', 1.8, 'MarkerSize', 9);
grid on; xlim([3.5 16.5]);
xlabel('ADC Resolution (bits)', 'FontWeight', 'bold'); ylabel('SQNR (dB)', 'FontWeight', 'bold');
title('4. ADC Quantization: SQNR vs. Bit Depth', 'FontWeight', 'bold');
legend('Analytical (6.02N + 1.76 dB)', 'Custom imp\_adc', 'MATLAB Fixed-Point (fi)', 'Location', 'northwest');

subplot(1, 2, 2);
plot(r_custom, rc_int_c, 'b-', 'LineWidth', 1.4); hold on;
plot(r_custom, rc_int_mw, 'r--', 'LineWidth', 1.2);
xlim([0 120]); ylim([-55 5]); grid on;
xlabel('Range (m)', 'FontWeight', 'bold'); ylabel('Normalized Magnitude (dB)', 'FontWeight', 'bold');
title('5. FMCW Interference (SIR = 0 dB, Opposite Slope)', 'FontWeight', 'bold');
legend('Custom imp\_interference', 'MATLAB Down-Chirp dechirp()', 'Location', 'northeast');
sgtitle('Figure 5: RF Impairments Validation (ADC Quantization & Mutual Interference)', 'FontSize', 13, 'FontWeight', 'bold');
exportgraphics(f5, fullfile(valDir, 'fig5_impairments_adc_interference.png'), 'Resolution', 300);

fprintf('[OK] All 5 figures generated & saved at 300 DPI in:\n     %s\n', valDir);

%% Helpers
function rcut_dB = get_range_cut_dB(x_in, p, d_idx, peak_ref)
    [RD_in, ~, ~, ~, ~] = custom_range_doppler_sl(x_in, p);
    rcut_dB = 20 * log10(RD_in(:, d_idx, 1) / (peak_ref + eps) + 1e-12);
end

% Exact copies of the team's GitHub impairment functions as local functions
% so they can NEVER be shadowed by open/loaded Simulink models (.slx) with
% the same names (e.g., imp_phase_noise.slx, noise_f.slx, imp_IQ_imbalance.slx).
function [data_noisy, noise, signal_power, noise_power] = custom_noise_f(data, SNR_sample_dB)
    signal_power = mean(abs(data(:)).^2);
    SNR_sample   = 10^(SNR_sample_dB/10);
    noise_power  = signal_power / SNR_sample;
    [Ns, Nc]     = size(data);
    noise        = sqrt(noise_power/2) * (randn(Ns, Nc) + 1j*randn(Ns, Nc));
    data_noisy   = data + noise;
end

function y = custom_imp_IQ_imbalance(x, g, eps_)
    y = real(x) + 1j*g*(sin(eps_)*real(x) + cos(eps_)*imag(x));
end

function y = custom_imp_phase_noise(x, sigma)
    phi = cumsum(sigma * randn(size(x, 1), size(x, 2)), 1); % Ns x Nc, new walk per chirp
    y   = x .* exp(1j * phi);                              % same LO noise on all antennas
end

function y = custom_imp_adc(x, n_bits, v_fs)
    if nargin < 3 || isempty(v_fs), v_fs = 1.0; end
    if nargin < 2 || isempty(n_bits) || isinf(n_bits), y = x; return; end
    delta   = (2 * v_fs) / (2^n_bits);
    xi_clip = min(max(real(x), -v_fs), v_fs);
    xq_clip = min(max(imag(x), -v_fs), v_fs);
    xi_q    = delta * round(xi_clip / delta);
    xq_q    = delta * round(xq_clip / delta);
    min_c   = -v_fs;
    max_c   = v_fs - delta;
    y       = complex(min(max(xi_q, min_c), max_c), min(max(xq_q, min_c), max_c));
end

function y = custom_imp_interference(x, sir_db, S_int, df0, p)
    if isempty(sir_db) || isinf(sir_db), y = x; return; end
    [Ns, Nc, Nrx] = size(x);
    t_fast      = (0:Ns-1).' / p.fs;
    sig_power   = mean(abs(x(:)).^2);
    amp_int     = sqrt(sig_power * 10^(-sir_db / 10));
    interf_cube = zeros(Ns, Nc, Nrx);
    slope_diff  = S_int - p.S;
    for m = 1:Nc
        t_offset    = mod((m - 1) * 0.37 * p.Tr, p.Tr) - 0.5 * p.Tr;
        dt          = t_fast - t_offset;
        f_inst      = df0 + slope_diff * dt;
        phase_inst  = 2 * pi * (df0 * dt + 0.5 * slope_diff * dt.^2);
        in_window   = (t_fast >= 0) & (t_fast < p.Tr) & (abs(f_inst) <= (p.fs / 2));
        burst       = amp_int * exp(1j * phase_inst) .* in_window;
        phase_chirp = exp(1j * 2 * pi * rand());
        for rx = 1:Nrx
            interf_cube(:, m, rx) = burst * phase_chirp;
        end
    end
    y = x + interf_cube;
end

% --- Bundled Custom Core Radar Functions (exact repo copies) ---

function p = custom_radar_params(N) %#codegen
% 77 GHz FMCW Automotive Radar Parameters (Milestone 1 & 2)

if nargin < 1
    N = 1;
end

% Carrier and FMCW parameters
p.fc = 77e9;                % Carrier frequency [Hz]
p.B  = 300e6;               % Chirp bandwidth [Hz]
p.Tr = 40e-6;               % Chirp duration [s]
p.Tc = N * 50e-6;           % Chirp repetition interval [s]
p.S  = p.B / p.Tr;          % Chirp slope [Hz/s]

% ADC parameters
p.fs = 6.4e6;               % Sampling frequency [Hz]
p.Ns = 256;                 % Samples per chirp
p.Nc = 128;                 % Chirps per frame

% Antenna parameters
p.Nrx = 4;                  % Number of RX antennas

% Physical constants
p.c      = 299792458;       % Speed of light [m/s]
p.lambda = p.c / p.fc;      % Wavelength [m]
p.d      = p.lambda / 2;    % RX antenna spacing [m]

% Radar performance parameters
p.res  = p.c / (2 * p.B);        % Range resolution [m]
p.vmax = p.lambda / (4 * p.Tc);  % Maximum unambiguous velocity [m/s]

% Simulink parameters
p.num_targets = 4;
end

function x = custom_gen_rd_data_sl(targets, sigma, num_targets, C, p) %#codegen
% Fixed-size FMCW radar cube generator for Simulink (p.Ns x p.Nc x p.Nrx complex)
% Inputs:
%   targets     - MAX_TARGETS x 3 double: [range(m), speed(m/s), angle(deg)]
%   sigma       - MAX_TARGETS x 1 double: target RCS [m^2]
%   num_targets - scalar (double/uint32): number of active rows in targets
%   C           - scalar double: radar constant Pt*Gt*Gr*lambda^2/(4*pi)^3
%   p           - Non-tunable RadarParamsBus struct from radar_data.sldd
% Output:
%   x           - 256 x 128 x 4 complex double baseband beat-signal cube

x    = complex(zeros(p.Ns, p.Nc, p.Nrx));
slow = 0:(p.Nc - 1);                          % 1 x Nc
fast = (0:(p.Ns - 1)).';                      % Ns x 1
ant  = reshape(0:(p.Nrx - 1), 1, 1, p.Nrx);   % 1 x 1 x Nrx

maxT = size(targets, 1);
for index = 1:maxT
    if index <= num_targets && targets(index, 1) > 0
        R     = targets(index, 1);
        v     = targets(index, 2);
        theta = targets(index, 3);

        Pr = (C * sigma(index)) / (R^4);
        A  = sqrt(Pr);

        delta_w = pi * ant * sind(theta);
        fd      = 2 * v * p.fc / p.c;
        fb      = 2 * p.S * R / p.c;

        phase = 2 * pi * fb * fast / p.fs + 2 * pi * fd * slow * p.Tc + delta_w;
        x = x + A * exp(1j * phase);
    end
end
end

function [RD_cube, RD_dB, range_axis, velocity_axis, X_doppler] = custom_range_doppler_sl(x, p) %#codegen
% Fixed-size 2D Range-Doppler FFT for Simulink (256 x 128 x 4 complex cube)
% Inputs:
%   x             - 256 x 128 x 4 complex double baseband cube
%   p             - RadarParamsBus struct from radar_params()
% Outputs:
%   RD_cube       - 256 x 128 x 4 double normalized magnitude per antenna
%   RD_dB         - 256 x 128 double normalized dB map (antenna 1)
%   range_axis    - 256 x 1 double [m]
%   velocity_axis - 1 x 128 double [m/s]
%   X_doppler     - 256 x 128 x 4 complex double 2D FFT cube (fftshifted)

Ns = 256;
Nc = 128;

lambda = p.c / p.fc;
wr = reshape(hann(Ns), Ns, 1, 1);
wd = reshape(hann(Nc).', 1, Nc, 1);

x_windowed = x .* wr .* wd;

X_range   = fft(x_windowed, Ns, 1);
X_doppler = fftshift(fft(X_range, Nc, 2), 2);

range_axis    = (0:(Ns - 1)).' * (p.fs / Ns) * (p.c / (2 * p.S));
fd_axis       = (-Nc/2 : Nc/2 - 1) / (Nc * p.Tc);
velocity_axis = fd_axis * (lambda / 2);

G_coh   = sum(wr(:)) * sum(wd(:));
RD_cube = abs(X_doppler) / G_coh;
RD1     = RD_cube(:, :, 1);
RD_dB   = 20 * log10(RD1 / (max(RD1(:)) + eps) + eps);
end

function [rows, cols, pw, n] = custom_targets_selected_sl(cfar_masks, cube_noisy, r, speed) %#codegen
% Fixed-size 4-antenna CFAR intersection, power sorting, and deduplication
% Inputs:
%   cfar_masks - 256 x 128 x 4 logical (CFAR detection mask per RX antenna)
%   cube_noisy - 256 x 128 x 4 complex double (X_doppler cube)
%   r          - 256 x 1 double range axis [m]
%   speed      - 1 x 128 double velocity axis [m/s]
% Outputs:
%   rows       - 32 x 1 double range bin indices of unique targets
%   cols       - 32 x 1 double Doppler bin indices of unique targets
%   pw         - 32 x 1 double 4-antenna average FFT power (|X_doppler|^2)
%   n          - uint32 scalar count of valid unique targets in 1:n

Ns          = 256;
Nc          = 128;
MAX_DETS    = 32;
MAX_CANDS   = 256;
range_th    = 1.0;
velocity_th = 1.0;

rows = zeros(MAX_DETS, 1);
cols = zeros(MAX_DETS, 1);
pw   = zeros(MAX_DETS, 1);
n    = uint32(0);

% 1. Intersect CFAR detections across all 4 RX antennas
mutual = cfar_masks(:, :, 1) & cfar_masks(:, :, 2) & ...
         cfar_masks(:, :, 3) & cfar_masks(:, :, 4);

% 2. Average FFT power across the 4 RX antennas
P4 = mean(abs(cube_noisy).^2, 3);

% Collect mutual detections into fixed-size buffers (strict fixed-size codegen)
cand_r  = zeros(MAX_CANDS, 1);
cand_c  = zeros(MAX_CANDS, 1);
cand_pw = -ones(MAX_CANDS, 1);
n_cand  = uint32(0);

for c = 1:Nc
    for rr = 1:Ns
        if mutual(rr, c) && n_cand < MAX_CANDS
            n_cand = n_cand + 1;
            cand_r(n_cand)  = rr;
            cand_c(n_cand)  = c;
            cand_pw(n_cand) = P4(rr, c);
        end
    end
end

if n_cand == 0
    return;
end

% 3. Sort candidates by descending power
[~, order] = sort(cand_pw, 'descend');

% 4. Deduplicate nearby (range, velocity) cells keeping the strongest peak
unique_rv = zeros(MAX_DETS, 2);

for k = 1:MAX_CANDS
    if k > n_cand
        break;
    end
    idx_c = order(k);
    rb    = cand_r(idx_c);
    db    = cand_c(idx_c);

    cand_range = r(rb);
    cand_vel   = speed(db);

    duplicate = false;
    for u = 1:MAX_DETS
        if u > n
            break;
        end
        if abs(unique_rv(u, 1) - cand_range) < range_th && ...
           abs(unique_rv(u, 2) - cand_vel)   < velocity_th
            duplicate = true;
            break;
        end
    end

    if ~duplicate && n < MAX_DETS
        n = n + 1;
        unique_rv(n, 1) = cand_range;
        unique_rv(n, 2) = cand_vel;
        rows(n) = rb;
        cols(n) = db;
        pw(n)   = cand_pw(idx_c);
    end
end

% 5. Updated GitHub RCS fix: 3-point log-parabolic Hann scalloping-loss compensation
%    (Matches functions/Frame.m & simulink blocks/system.slx, codegen-safe!)
amp_map = sqrt(max(P4, 0));
for k = 1:MAX_DETS
    if k > n
        break;
    end
    rk = rows(k);
    ck = cols(k);
    % Doppler sub-bin offset (periodic wrap mod Nc)
    ck_l = mod(ck - 2, Nc) + 1;
    ck_r = mod(ck, Nc) + 1;
    dd   = hann_subbin_offset(amp_map(rk, ck_l), amp_map(rk, ck), amp_map(rk, ck_r));
    % Range sub-bin offset (skip edges)
    if rk > 1 && rk < Ns
        dr = hann_subbin_offset(amp_map(rk - 1, ck), amp_map(rk, ck), amp_map(rk + 1, ck));
    else
        dr = 0;
    end
    hl_gain = hann_scallop_gain(dd) * hann_scallop_gain(dr);
    pw(k)   = (amp_map(rk, ck)^2) / (hl_gain^2);
end
end

function d = hann_subbin_offset(amp_l, amp_c, amp_r) %#codegen
    % 3-point log-parabolic interpolation offset clamped to [-0.5, +0.5]
    ll    = 20 * log10(amp_l + eps);
    lc    = 20 * log10(amp_c + eps);
    lr    = 20 * log10(amp_r + eps);
    denom = min(ll - 2 * lc + lr, -eps);
    d     = max(min(0.5 * (ll - lr) / denom, 0.5), -0.5);
end

function g = hann_scallop_gain(d) %#codegen
    % Hann window Dirichlet main-lobe loss factor at fractional bin offset d
    g = (sin(pi * d + eps) / (pi * d + eps)) / (1 - d^2);
end

function angles = custom_angle_estimate_sl(cube_noisy, rows, cols, n) %#codegen
% Fixed-size 64-point spatial FFT angle estimation for selected targets
% Inputs:
%   cube_noisy - 256 x 128 x 4 complex double (X_doppler cube)
%   rows       - 32 x 1 double range bin indices
%   cols       - 32 x 1 double Doppler bin indices
%   n          - uint32 scalar number of valid targets
% Output:
%   angles     - 32 x 1 double estimated azimuth angles [deg]

Nangle   = 64;
MAX_DETS = 32;

angles     = zeros(MAX_DETS, 1);
angle_axis = asind(2 * (-Nangle/2 : Nangle/2 - 1).' / Nangle);

for k = 1:MAX_DETS
    if k > n
        break;
    end
    rb = rows(k);
    db = cols(k);

    v_ant = complex(zeros(1, 4));
    for a = 1:4
        v_ant(a) = cube_noisy(rb, db, a);
    end

    spec    = fftshift(fft(v_ant, Nangle));
    [~, ia] = max(abs(spec));
    angles(k) = angle_axis(ia);
end
end

function dets = custom_detection_table_sl(rows, cols, angles, pw, n, r, speed, C) %#codegen
% Fixed-size detection table builder with physical received power & RCS estimation
% Inputs:
%   rows   - 32 x 1 double range bin indices
%   cols   - 32 x 1 double Doppler bin indices
%   angles - 32 x 1 double estimated azimuth angles [deg]
%   pw     - 32 x 1 double 4-antenna average FFT power (|X_doppler|^2)
%   n      - uint32 scalar number of valid detections
%   r      - 256 x 1 double range axis [m]
%   speed  - 1 x 128 double velocity axis [m/s]
%   C      - scalar double radar constant Pt*Gt*Gr*lambda^2/(4*pi)^3
% Output:
%   dets   - 32 x 5 double [Range(m), Speed(m/s), Angle(deg), Pr(W), RCS(m^2)]

MAX_DETS = 32;
G_coh    = sum(hann(256)) * sum(hann(128));
dets     = zeros(MAX_DETS, 5);

for k = 1:MAX_DETS
    if k > n
        break;
    end
    R  = r(rows(k));
    Pr = pw(k) / (G_coh^2);   % Normalize 2D FFT coherent gain squared to recover Pr
    dets(k, 1) = R;
    dets(k, 2) = speed(cols(k));
    dets(k, 3) = angles(k);
    dets(k, 4) = Pr;
    dets(k, 5) = Pr * (R^4) / C;
end
end
