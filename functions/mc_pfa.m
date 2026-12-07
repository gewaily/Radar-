function measured_Pfa = mc_pfa(p, noise_power, window_r, window_d, ...
    NFFT_r, NFFT_d, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, ...
    alpha, numMaps, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference)

totalFalseAlarms = 0;

%Impairment parameters
eps_     = deg2rad(5);
g        = 1.012;
sigma = 0.01;
n_bits   = 4;
sir_db   = -10;
S_int    = -p.S;
df0      = 0;

numRows = NFFT_r;
numCols = NFFT_d;

rangeMargin   = numTrainingRange + numGuardRange;
dopplerMargin = numTrainingDoppler + numGuardDoppler;

testedCellsPerMap = (numRows - 2*rangeMargin) * (numCols - 2*dopplerMargin);

window_r    = window_r(:);
window_d    = window_d(:).';
win2d       = window_r * window_d;
noise_scale = sqrt(noise_power/2);

for k = 1:numMaps
    noise_test = noise_scale * (randn(p.Ns, p.Nc) + 1j*randn(p.Ns, p.Nc));
    if enable_IQ_imbalance
        noise_test = imp_IQ_imbalance(noise_test, g, eps_);
    end

    if enable_phase_noise
        noise_test = imp_phase_noise(noise_test, sigma);
    end

    if enable_ADC
        v_fs = 4 * sqrt(mean(abs(noise_test(:)).^2) / 2);
        noise_test = imp_adc(noise_test, n_bits, v_fs);
    end

    if enable_interference
        noise_test = imp_interference(noise_test, sir_db, S_int, df0, p);
    end

    % Window, 2D FFT, power map, and 2D CA-CFAR
    noise_windowed   = noise_test .* win2d;
    noise_range_fft  = fft(noise_windowed, NFFT_r, 1);
    noise_RD_test    = fftshift(fft(noise_range_fft, NFFT_d, 2), 2);
    noise_power_test = abs(noise_RD_test).^2;

    noise_detections = cfar_ca_2d(noise_power_test, numTrainingRange, numGuardRange, ...
        numTrainingDoppler, numGuardDoppler, alpha);

    totalFalseAlarms = totalFalseAlarms + sum(noise_detections(:));
end

totalTestedCells = numMaps * testedCellsPerMap;
measured_Pfa     = totalFalseAlarms / totalTestedCells;
end