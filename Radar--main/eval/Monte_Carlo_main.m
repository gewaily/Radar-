%clear; clc; close all;

%%Precompute Setup Once
TF = 6/5;
p1 = radar_params(1);
p2 = radar_params(TF);

win_r = hann(p1.Ns);
win_d = hann(p1.Nc).';
[~, ~, ~, G_total_dB] = fft_gain(win_d, win_r);

Pfa_design = 1e-4;
SNR_inp_vec = -35 : 1 : -20;       % 15 sample-SNR values [dB]
SNR_rd_vec  = SNR_inp_vec + G_total_dB;     % Corresponding RD-cell SNR [dB]
N_trials    = 200;                          % Trials per SNR point (fast + smooth)

numTrainingRange   = 4;
numGuardRange      = 2;
numTrainingDoppler = 4;
numGuardDoppler    = 2;
N_cfar     = 144;
alpha      = N_cfar * (Pfa_design^(-1/N_cfar) - 1);
N_pfa_maps = 20;                           % 100 noise maps per case

% Detection matching tolerances
dR = p1.c / (2 * p1.B);
dV = p1.lambda / (2 * p1.Nc * p1.Tc);
range_tol = 3 * dR;
vel_tol   = 5 * dV;

% Cases: {Name, [enable_noise, enable_IQ, enable_PN, enable_ADC, enable_Int]}
cases = {
    'Baseline (Ideal)', [1, 0, 0, 0, 0];
    'IQ Imbalance',     [1, 1, 0, 0, 0];
    'Phase Noise',      [1, 0, 1, 0, 0];
    'ADC Quantization', [1, 0, 0, 1, 0];
    'Interference',     [1, 0, 0, 0, 1];
};
num_cases = size(cases, 1);

%%Theoretical Curve (Albersheim's Equation)
Pd_theory = linspace(0.05, 0.99, 300);
A = log(0.62 / Pfa_design);
B = log(Pd_theory ./ (1 - Pd_theory));
SNR_theory_dB = 9.98 * log10(A + 0.12*A.*B + 1.7*B);
SNR_90_theory = interp1(Pd_theory, SNR_theory_dB, 0.9);

%%Monte Carlo Loop (Pd vs SNR & Pfa per Case)
Pd_matrix   = zeros(num_cases, length(SNR_inp_vec));
Pfa_meas    = zeros(num_cases, 1);
SNR_90_case = zeros(num_cases, 1);

t_start = tic;
for c = 1:num_cases
    case_name = cases{c, 1};
    flags = cases{c, 2};
    en_n = flags(1); en_iq = flags(2); en_pn = flags(3); en_adc = flags(4); en_int = flags(5);

    fprintf('[%.1fs] Running case %d/%d: %s (Pfa maps = %d)...\n', ...
        toc(t_start), c, num_cases, case_name, N_pfa_maps);

    Pfa_meas(c) = Detector_noiseonly_pfa(p1, 1.0, win_r, win_d, p1.Ns, p1.Nc, ...
        numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, ...
        alpha, N_pfa_maps, en_iq, en_pn, en_adc, en_int, true);

    for s = 1:length(SNR_inp_vec)
        t_step = tic;
        snr_in = SNR_inp_vec(s);
        hits = 0;

        parfor tr = 1:N_trials
            T_rand = random_target();
            det_targets = main_func(T_rand, snr_in, en_n, en_iq, en_pn, en_adc, en_int, true);

            if ~isempty(det_targets)
                r_err = abs(det_targets(:, 1) - T_rand(1));
                v_err = abs(det_targets(:, 2) - T_rand(2));
                if any((r_err <= range_tol) & (v_err <= vel_tol))
                    hits = hits + 1;
                end
            end
        end

        Pd_matrix(c, s) = hits / N_trials;
        fprintf('   [%2d/%2d] SNR_in = %+5.1f dB (SNR_RD = %5.1f dB) -> Pd = %.3f (step %.1fs | total %.1fs)\n', ...
            s, length(SNR_inp_vec), snr_in, SNR_rd_vec(s), Pd_matrix(c, s), toc(t_step), toc(t_start));
    end

    pd_curve  = Pd_matrix(c, :);
    idx_below = find(pd_curve < 0.9, 1, 'last');
    idx_above = find(pd_curve >= 0.9, 1, 'first');
    if ~isempty(idx_below) && ~isempty(idx_above) && idx_above > idx_below
        SNR_90_case(c) = interp1(pd_curve([idx_below, idx_above]), SNR_rd_vec([idx_below, idx_above]), 0.9);
    elseif ~isempty(idx_above) && idx_above == 1
        SNR_90_case(c) = SNR_rd_vec(1);
    else
        SNR_90_case(c) = NaN;
    end

    save('mc_step6_results.mat', 'Pd_matrix', 'Pfa_meas', 'SNR_90_case', ...
        'SNR_inp_vec', 'SNR_rd_vec', 'SNR_theory_dB', 'Pd_theory', 'SNR_90_theory', 'cases');
end

%%Output 1: Pd vs RD-Cell SNR Plot
figure('Name', 'Step 6: Pd vs SNR', 'Color', 'w');
plot(SNR_theory_dB, Pd_theory, 'k--', 'LineWidth', 2, 'DisplayName', 'Theory (Albersheim)');
hold on; grid on;

colors = lines(num_cases);
for c = 1:num_cases
    plot(SNR_rd_vec, Pd_matrix(c, :), '-o', 'Color', colors(c, :), ...
         'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', cases{c, 1});
end

yline(0.9, 'r:', 'P_d = 0.9', 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
xlabel('Post-FFT RD-Cell SNR (dB)');
ylabel('Probability of Detection (P_d)');
title(sprintf('Monte Carlo Detection Performance (P_{fa} = %.0e, %d Trials/SNR)', Pfa_design, N_trials));
legend('Location', 'southeast');
xlim([min(SNR_rd_vec), max(SNR_rd_vec)]);
ylim([0, 1.05]);

%%Output 2: Impairment Cost & Pfa Summary Table
SNR_90_baseline = SNR_90_case(1);
Diff_vs_Theory  = SNR_90_case - SNR_90_theory;
Impairment_Cost = SNR_90_case - SNR_90_baseline;

SummaryTable = table( ...
    cases(:, 1), ...
    Pfa_meas, ...
    repmat(SNR_90_theory, num_cases, 1), ...
    SNR_90_case, ...
    Diff_vs_Theory, ...
    Impairment_Cost, ...
    'VariableNames', {'Case', 'Measured_Pfa', 'Theory_SNR90_dB', 'Measured_SNR90_dB', 'Diff_vs_Theory_dB', 'Impairment_Cost_dB'} ...
);

disp(SummaryTable);
