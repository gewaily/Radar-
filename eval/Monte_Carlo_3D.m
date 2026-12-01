%clear; clc; close all;

%%Radar & CFAR Setup (Matches Original Architecture)
p = radar_params(1);
N_rx = 4;
numTrainingRange   = 4;
numGuardRange      = 2;
numTrainingDoppler = 4;
numGuardDoppler    = 2;

Pfa_single = 1e-4; 
N_cells    = (2*numTrainingRange + 2*numGuardRange + 1) * (2*numTrainingDoppler + 2*numGuardDoppler + 1) ...
           - (2*numGuardRange + 1) * (2*numGuardDoppler + 1);
alpha      = N_cells * (Pfa_single^(-1/N_cells) - 1);

%FFT processing gain
[~, ~, ~, G_total_dB] = fft_gain(hann(p.Nc).', hann(p.Ns));

%%Monte Carlo Settings
Trials     = 200;
SNR_in_vec = -45 : 1 : -20; 
%Single-antenna post-FFT SNR
SNR_rd_vec = real(SNR_in_vec + real(G_total_dB));

SNRrd = SNRin + integration gain - CFAR loss - Impairment cost - antenna integration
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
eps_   = deg2rad(10); 
g      = 1.1;
sigma  = 0.05;
n_bits = 4; 
v_fs   = 1;
sir_db = -10; 
S_int  = -p.S; 
df0    = 0;

% Pre-build local 2D CA-CFAR training mask
r_rad = numTrainingRange + numGuardRange;
v_rad = numTrainingDoppler + numGuardDoppler;
cfar_mask = true(2*r_rad + 1, 2*v_rad + 1);
cfar_mask(numTrainingRange+1 : end-numTrainingRange, ...
          numTrainingDoppler+1 : end-numTrainingDoppler) = false;

[~, ~, range_axis, velocity_axis, ~] = range_doppler(zeros(p.Ns, p.Nc), p);
nR = length(range_axis);
nV = length(velocity_axis);

Pd_sim = zeros(numScen, length(SNR_in_vec));

%%Monte Carlo Loop
for k = 1:length(SNR_in_vec)
    snr_curr = SNR_in_vec(k);
    det = zeros(numScen, 1);

    parfor tr = 1:Trials
        % Random target
        R_rand   = 15 + (110 - 15) * rand();
        v_rand   = -15 + 30 * rand();
        ang_rand = -30 + 60 * rand();

        [~, ant1, ant2, ant3, ant4] = gen_rd_data([R_rand, v_rand, ang_rand], 1, p);
        cube_clean = cat(3, ant1, ant2, ant3, ant4);
        cube_noisy = zeros(size(cube_clean));
        for rx = 1:N_rx
            [cube_noisy(:, :, rx), ~, ~, ~] = noise_f(cube_clean(:, :, rx), snr_curr);
        end

        [~, r_idx] = min(abs(range_axis - R_rand));
        [~, v_idx] = min(abs(velocity_axis - v_rand));

        hits = zeros(numScen, 1);

        for s = 1:numScen
            det_maps = false(3, 3, N_rx);
            for rx = 1:N_rx
                sig = cube_noisy(:, :, rx);
                switch s
                    case 1
                       sig = sig;
                    case 2 % IQ Imbalance
                        sig = imp_IQ_imbalance(sig, g, eps_);
                    case 3 % Phase Noise
                        sig = imp_phase_noise(sig, sigma);
                    case 4 % ADC
                        sig = imp_adc(sig, n_bits, v_fs);
                    case 5 % Interference
                        sig = imp_interference(sig, sir_db, S_int, df0, p);
                    case 6 % All Impairments
                        sig = imp_IQ_imbalance(sig, g, eps_);
                        sig = imp_phase_noise(sig, sigma);
                        sig = imp_adc(sig, n_bits, v_fs);
                        sig = imp_interference(sig, sir_db, S_int, df0, p);
                end

                [RD, ~, ~, ~, ~] = range_doppler(sig, p);
                RD_pow = RD.^2;

                %2D CA-CFAR around target cell
                for dr = -1:1
                    for dv = -1:1
                        rr = r_idx + dr;
                        vv = v_idx + dv;
                        if rr > r_rad && rr <= nR - r_rad && vv > v_rad && vv <= nV - v_rad
                            patch = RD_pow(rr - r_rad : rr + r_rad, vv - v_rad : vv + v_rad);
                            noise_est = mean(patch(cfar_mask));
                            if RD_pow(rr, vv) > alpha * noise_est
                                det_maps(dr + 2, dv + 2, rx) = true;
                            end
                        end
                    end
                end
            end

            %mutual detection
            mutual_det = all(det_maps, 3);
            hits(s) = any(mutual_det(:));
        end
        det = det + hits;
    end

    Pd_sim(:, k) = det / Trials;
end

%%Theoretical Curve
Pd_sys_theory    = 0.01 : 0.01 : 0.99;
Pd_single_theory = Pd_sys_theory.^(1 / N_rx);

A_alb = log(0.62 / Pfa_single);
B_alb = log(Pd_single_theory ./ (1 - Pd_single_theory));
SNR_theory_dB = real(10 * log10(A_alb + 0.12 * A_alb .* B_alb + 1.7 * B_alb));
theory09 = interp1(Pd_sys_theory, SNR_theory_dB, 0.9);

%%Compute SNR & Cost at Pd = 0.90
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

%%Plot Pd vs SNR & SNR Cost
figure('Position', [100, 100, 850, 550]);
plot(SNR_theory_dB, Pd_sys_theory, 'w--', 'LineWidth', 2, 'DisplayName', 'Theory');
hold on; grid on;

colors = lines(numScen);
markers = {'o-', 's-', '^-', 'd-', 'v-', 'p-'};
for s = 1:numScen
    plot(SNR_rd_vec, real(Pd_sim(s, :)), markers{s}, 'Color', colors(s,:), ...
         'LineWidth', 1.5, 'MarkerSize', 6, 'DisplayName', scenario{s});
end

yline(0.9, 'r:', 'LineWidth', 1.2, 'DisplayName', 'P_d = 0.9 Target');
xlabel('Single-Antenna Post-FFT RD-Cell SNR (dB)');
ylabel('System Probability of Detection (P_{d,sys})');
title(sprintf('4-Antenna Detection (P_{fa,single} = 10^{-4}, %d Trials)', Trials));
legend('Location', 'southeast');
xlim([min(SNR_rd_vec), max(SNR_rd_vec)]);
ylim([0, 1.05]);

figure('Position', [150, 150, 800, 450]);
bar(real(cost09(2:end)));
set(gca, 'XTickLabel', scenario(2:end));
ylabel('SNR Cost at P_{d,sys} = 0.90 (dB)');
title('4-Antenna SNR Cost per Impairment vs. Baseline');
grid on;

%%Summary Table
fprintf('\nTheory @ Pd=0.90     : %6.2f dB\n', theory09);
fprintf('Baseline - Theory    : %+6.2f dB \n\n', base_vs_theory);
fprintf('Scenario          | SNR@0.9   | Cost@0.9\n');
fprintf('------------------------------------------\n');
for s = 1:numScen
    fprintf('%-17s | %6.2f dB | %+6.2f dB\n', scenario{s}, SNR_at_09(s), cost09(s));
end