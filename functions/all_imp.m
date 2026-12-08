function [A1, X_doppler, row, col, range_axis, velocity_axis, RD_power] = all_imp(antenna1, T, p, SNR_inp, enable_noise, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference, quiet)
eps_ = deg2rad(5);
g = 1.012;
sigma = 0.01;
n_bits = 16;
v_fs = 1;
sir_db = 0;
S_int = -p.S;
df0 = 5000;
[Ns, Nc] = size(antenna1);
clean_data=antenna1;

if enable_noise
    [X, noise, ~, noise_power] = noise_f(antenna1, SNR_inp);
else
    noise=zeros(Nc,Ns);
    X = antenna1;
    A1 = X;
end

if enable_IQ_imbalance
    A1 = imp_IQ_imbalance(X, g, eps_);
else
    A1 = X;
end

if enable_phase_noise
    A1 = imp_phase_noise(A1, sigma);
end

if enable_ADC
   G=392*v_fs; %% v_fs*(1/max amp) assuming sigma =100 and R=1
   A1=G*A1;
    A1 = imp_adc(A1, n_bits, v_fs);
    A1=A1/G;
end

if enable_interference
    A1 = imp_interference(A1, sir_db, S_int, df0, p);
end

[RD, RD_dB, range_axis, velocity_axis, X_doppler] = range_doppler(A1, p);
RD_power = RD.^2;

numTrainingRange = 4;
numGuardRange = 2;
numTrainingDoppler = 4;
numGuardDoppler = 2;
Pfa = 1e-4;
N = 144;
alpha = N * (Pfa^(-1/N) - 1);

detections = cfar_ca_2d(RD_power, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha);
[row, col] = find(detections);

if ~quiet
    numMaps = 100;
    plot_rd(RD_dB, range_axis, velocity_axis);

    figure;
    imagesc(10*log10(RD + eps));
    axis xy;
    colorbar;
    xlabel('Doppler Bin');
    ylabel('Range Bin');
    title('Range-Doppler Map with 2D CFAR Detections');
    hold on;
    plot(col, row, 'ro', 'MarkerSize', 5);

    for i = 1:size(T, 1)
        process_signal_noise(clean_data, noise, hann(p.Ns), hann(p.Nc), ...
            p.Ns, p.Nc, range_axis, velocity_axis, T(i,1), T(i,2), p, ...
            enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference);
    end
    fft_gain(hann(p.Nc).', hann(p.Ns));

    %%numRuns = 2;
    %%Pfa_results = zeros(1, numRuns);
    %%for run = 1:numRuns
        %%fprintf('\nValidation run %d of %d\n', run, numRuns);
        %%Pfa_results(run) = Detector_noiseonly_pfa(p, noise_power, hann(p.Ns), hann(p.Nc).', 256, 128, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha, numMaps, 0, 0, 0, 0, false);
    %%end

    %%average_Pfa = mean(Pfa_results);
    %%fprintf('\n FINAL PFA RESULTS \n');
    %%disp('Individual Pfa results:');
    %%disp(Pfa_results);
    %%fprintf('Average measured Pfa = %.6g\n', average_Pfa);
    %%fprintf('Design Pfa = %.6g\n', Pfa);
end
end
