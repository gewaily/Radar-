clear; clc; close all;

%%Radar & CFAR Setup
p = radar_params();

numTrainingRange   = 4;
numGuardRange      = 2;
numTrainingDoppler = 4;
numGuardDoppler    = 2;
Pfa   = 1e-4;
N     = (2*numTrainingRange + 2*numGuardRange + 1) * (2*numTrainingDoppler + 2*numGuardDoppler + 1) ...
      - (2*numGuardRange + 1) * (2*numGuardDoppler + 1);
alpha = N * (Pfa^(-1/N) - 1);

[~, ~, ~, G_total_dB] = fft_gain(hann(p.Nc).', hann(p.Ns));

%%Monte Carlo Settings
Trials  = 300;
SNR_in_vec = -35 : 1 : -15;
SNR_rd_vec = real(SNR_in_vec + real(G_total_dB));

scenario = {
    'Baseline', ...
    'IQ Imbalance', ...
    'Phase Noise', ...
    'ADC (4-bit)', ...
    'Interference', ...
    'All Impairments'
};
numScen = numel(scenario);

%Impairment parameters
eps_ = deg2rad(10); g = 1.1;
sigma = 0.05;
n_bits = 4; v_fs = 1;
sir_db = -10; S_int = -p.S; df0 = 0;

%Pre-build
r_rad = numTrainingRange + numGuardRange;
v_rad = numTrainingDoppler + numGuardDoppler;
cfar_mask = true(2*r_rad + 1, 2*v_rad + 1);
cfar_mask(numTrainingRange+1 : end-numTrainingRange, ...
          numTrainingDoppler+1 : end-numTrainingDoppler) = false;

[~, ~, range_axis, velocity_axis, ~] = range_doppler(zeros(p.Ns, p.Nc));
nR = length(range_axis);
nV = length(velocity_axis);

Pd_sim = zeros(numScen, length(SNR_in_vec));

%%Monte Carlo Loop
for k = 1:length(SNR_in_vec)
    snr_curr = SNR_in_vec(k);
    det = zeros(numScen, 1);

    parfor tr = 1:Trials
        R_rand = 15 + (120 - 10) * rand();
        v_rand = -15 + (15 - (-15)) * rand();
        [~, ant1, ~, ~, ~] = gen_rd_data([R_rand, v_rand, 0], 1);
        [sig_base, ~, ~, ~] = noise_f(ant1, snr_curr);

        [~, r_idx] = min(abs(range_axis - R_rand));
        [~, v_idx] = min(abs(velocity_axis - v_rand));

        hits = zeros(numScen, 1);

        for s = 1:numScen
            switch s
                case 1
                    sig = sig_base;
                case 2
                    sig = imp_IQ_imbalance(sig_base, g, eps_);
                case 3
                    sig = imp_phase_noise(sig_base, sigma);
                case 4
                    sig = imp_adc(sig_base, n_bits, v_fs);
                case 5
                    sig = imp_interference(sig_base, sir_db, S_int, df0);
                case 6
                    sig = sig_base;
                    sig = imp_IQ_imbalance(sig, g, eps_);
                    sig = imp_phase_noise(sig, sigma);
                    sig = imp_adc(sig, n_bits, v_fs);
                    sig = imp_interference(sig, sir_db, S_int, df0);
            end

            [RD, ~, ~, ~, ~] = range_doppler(sig);
            RD_pow = RD.^2;

            % Fast local 2D CA-CFAR
            detected = false;
            for dr = -1:1
                for dv = -1:1
                    rr = r_idx + dr;
                    vv = v_idx + dv;
                    if rr > r_rad && rr <= nR - r_rad && vv > v_rad && vv <= nV - v_rad
                        patch = RD_pow(rr - r_rad : rr + r_rad, vv - v_rad : vv + v_rad);
                        noise_est = mean(patch(cfar_mask));
                        if RD_pow(rr, vv) > alpha * noise_est
                            detected = true;
                            break;
                        end
                    end
                end
                if detected, break; end
            end

            hits(s) = detected;
        end
        det = det + hits;
    end

    Pd_sim(:, k) = det / Trials;
end

%%Theoretical Curve
Pd_theory = 0.01 : 0.01 : 0.99;
A_alb = log(0.62 / Pfa);
B_alb = log(Pd_theory ./ (1 - Pd_theory));
SNR_theory_dB = real(9.98 * log10(A_alb + 0.12 * A_alb .* B_alb + 1.7 * B_alb));
theory09 = interp1(Pd_theory, SNR_theory_dB, 0.9);

%%Compute SNR Required & Cost at Pd = 0.90
target_Pd = 0.9;
SNR_at_09 = nan(numScen, 1);

for s = 1:numScen
    [pd_u, idx_u] = unique(real(Pd_sim(s, :)), 'stable');
    snr_u = SNR_rd_vec(idx_u);
    if numel(pd_u) >= 2 && max(pd_u) >= target_Pd && min(pd_u) <= target_Pd
        SNR_at_09(s) = interp1(pd_u, snr_u, target_Pd);
    end
end

cost09 = SNR_at_09 - SNR_at_09(1);
base_vs_theory = SNR_at_09(1) - theory09;

%%Pd vs. RD-Cell SNR
figure('Position', [100, 100, 850, 550]);
plot(SNR_theory_dB, Pd_theory, 'k--', 'LineWidth', 2, 'DisplayName', 'Theory (Albersheim)');
hold on; grid on;

colors = lines(numScen);
markers = {'o-', 's-', '^-', 'd-', 'v-', 'p-'};
for s = 1:numScen
    plot(SNR_rd_vec, real(Pd_sim(s, :)), markers{s}, 'Color', colors(s,:), ...
         'LineWidth', 1.5, 'MarkerSize', 6, 'DisplayName', scenario{s});
end

yline(0.9, 'r:', 'LineWidth', 1.2, 'DisplayName', 'P_d = 0.9 Target');
xlabel('Post-FFT RD-Cell SNR (dB)');
ylabel('Probability of Detection (P_d)');
title(sprintf('Monte Carlo Detection Performance (P_{fa} = 10^{-4}, %d Trials)', Trials));
legend('Location', 'southeast');
xlim([min(SNR_rd_vec), max(SNR_rd_vec)]);
ylim([0, 1.05]);


%% Summary
fprintf('\nTheory @ Pd=0.90     : %6.2f dB\n', theory09);
fprintf('Baseline - Theory    : %+6.2f dB\n\n', base_vs_theory);
fprintf('Scenario          | SNR@0.9   | Cost@0.9\n');
fprintf('------------------------------------------\n');
for s = 1:numScen
    fprintf('%-17s | %6.2f dB | %+6.2f dB\n', scenario{s}, SNR_at_09(s), cost09(s));
end
