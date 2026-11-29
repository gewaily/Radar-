%%Monte Carlo Simulation
clear; clc; close all;
rng(42, 'twister');
p = radar_params();

eps_deg = rad2deg(1);
g = 1.1;
sigma = 0.01;
n_bits = 4;
v_fs = 0.7;
sir_db = 0;
S_int = -p.S;
df0 = 0;

numTrainingRange = 4;
numGuardRange = 2;
numTrainingDoppler = 4;
numGuardDoppler = 2;
Pfa = 1e-4;
N = (2*(numTrainingRange + numGuardRange) + 1) * ...
    (2*(numTrainingDoppler + numGuardDoppler) + 1) - ...
    (2*numGuardRange + 1) * (2*numGuardDoppler + 1);
alpha = N * (Pfa^(-1/N) - 1);

%Monte Carlo settings
snr_rd_vec = 0:1:20;
num_trials = 300;

proc_gain_dB = 10*log10(p.Ns * p.Nc) - 3.52;

%Scenarios tested
scenarios = { ...
    'No Impairments', ...
    'IQ Imbalance', ...
    'Phase Noise', ...
    'ADC Quantization', ...
    'Interference', ...
    'All Impairments' ...
};
num_scen = length(scenarios);
Pd = zeros(num_scen, length(snr_rd_vec));

%Range and velocity bin step sizes
dr = p.c / (2 * p.B);
dv = p.lambda / (2 * p.Nc * p.Tc);
num_snr = length(snr_rd_vec);

%CFAR neighborhood mask
rRad = numTrainingRange + numGuardRange;
vRad = numTrainingDoppler + numGuardDoppler;
mask = true(2*rRad + 1, 2*vRad + 1);
mask(numTrainingRange+1 : end-numTrainingRange, ...
     numTrainingDoppler+1 : end-numTrainingDoppler) = false;
nTrainCells = sum(mask(:));

%%Run Monte Carlo Simulation
for s = 1:num_scen
    fprintf('Running %d/%d: %s\n', s, num_scen, scenarios{s});
    Pd_row = zeros(1, num_snr);

    parfor i = 1:num_snr
        snr_rd = snr_rd_vec(i);
        snr_per_sample = snr_rd - proc_gain_dB;
        amp = 10^(snr_per_sample / 20);

        hits = 0;

        for t = 1:num_trials
            R_t = 15 + (100 - 15) * rand();
            v_t = -14 + (14 - (-14)) * rand();
            ang_t = -30 + 60 * rand();
            [x_cube, ~, ~, ~, ~] = gen_rd_data([R_t, v_t, ang_t], amp);
            x_ant1 = x_cube(:, :, 1);

            [x_noisy, ~, ~, ~] = noise_f(x_ant1, snr_per_sample);

            switch s
                case 1 % No impairments
                    x_sig = x_noisy;
                case 2 % IQ imbalance only
                    x_sig = imp_IQ_imbalance(x_noisy, g, eps_deg);
                case 3 % Phase noise only
                    x_sig = imp_phase_noise(x_noisy, sigma);
                case 4 % ADC quantization only
                    x_sig = imp_adc(x_noisy, n_bits, v_fs);
                case 5 % Interference only
                    x_sig = imp_interference(x_noisy, sir_db, S_int, df0);
                case 6 % All impairments together
                    x_sig = imp_IQ_imbalance(x_noisy, g, eps_deg);
                    x_sig = imp_phase_noise(x_sig, sigma);
                    x_sig = imp_adc(x_sig, n_bits, v_fs);
                    x_sig = imp_interference(x_sig, sir_db, S_int, df0);
            end

            [RD, ~, ~, ~, ~] = range_doppler(x_sig);
            RD_power = RD.^2;
            r_bin = round(R_t / dr) + 1;
            v_bin = round(v_t / dv) + p.Nc/2 + 1;

            r_min = max(rRad + 1, r_bin - 1);
            r_max = min(p.Ns - rRad, r_bin + 1);
            v_min = max(vRad + 1, v_bin - 1);
            v_max = min(p.Nc - vRad, v_bin + 1);

            detected = false;
            for r = r_min:r_max
                for v = v_min:v_max
                    patch = RD_power(r-rRad:r+rRad, v-vRad:v+vRad);
                    noise_est = sum(patch(mask)) / nTrainCells;
                    if RD_power(r, v) > alpha * noise_est
                        detected = true;
                        break;
                    end
                end
                if detected
                    break;
                end
            end

            if detected
                hits = hits + 1;
            end
        end

        Pd_row(i) = hits / num_trials;
    end

    Pd(s, :) = Pd_row;
end

%%Theoretical Curve
Pd_th = 0.05:0.01:0.99;
A = log(0.62 / Pfa);
B = log(Pd_th ./ (1 - Pd_th));
SNR_th_dB = 9.98 * log10(A + 0.12 * A .* B + 1.7 * B);

%%SNR Cost at Pd = 0.90
target_Pd = 0.90;
snr_90 = nan(1, num_scen);

for s = 1:num_scen
    idx = find(Pd(s, :) >= target_Pd, 1, 'first');
    if ~isempty(idx)
        if idx == 1
            snr_90(s) = snr_rd_vec(1);
        else
            x1 = snr_rd_vec(idx - 1);
            x2 = snr_rd_vec(idx);
            y1 = Pd(s, idx - 1);
            y2 = Pd(s, idx);
            snr_90(s) = x1 + (target_Pd - y1) * (x2 - x1) / (y2 - y1);
        end
    end
end

cost_dB = snr_90 - snr_90(1);

fprintf('\n--- SNR Cost at Pd = 0.90 ---\n');
for s = 1:num_scen
    fprintf('%-18s | SNR@0.9: %6.2f dB | Cost: %6.2f dB\n', ...
            scenarios{s}, snr_90(s), cost_dB(s));
end

%%Plots
%Pd vs SNR
figure;
plot(SNR_th_dB, Pd_th, 'k--', 'LineWidth', 2); hold on;
plot(snr_rd_vec, Pd(1, :), 'b-o', 'LineWidth', 1.8);
plot(snr_rd_vec, Pd(2, :), 'g-^', 'LineWidth', 1.5);
plot(snr_rd_vec, Pd(3, :), 'r-s', 'LineWidth', 1.5);
plot(snr_rd_vec, Pd(4, :), 'm-d', 'LineWidth', 1.5);
plot(snr_rd_vec, Pd(5, :), 'c-v', 'LineWidth', 1.5);
plot(snr_rd_vec, Pd(6, :), 'k-x', 'LineWidth', 2.0);
yline(0.9, ':k');
grid on;
xlabel('RD-Cell SNR (dB)');
ylabel('Probability of Detection (P_d)');
title('Step 6: P_d vs RD-Cell SNR');
legend({'Theory (Albersheim)', scenarios{:}}, 'Location', 'southeast');