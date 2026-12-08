function [ noise_cell_power, SNR_RD_dB] = process_signal_noise(data, noise, window_r, window_d, NFFT_r, NFFT_d, range_axis, velocity_axis, target_range, target_velocity, p, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference)

% Arrange the range and Doppler windows along the matching data dimensions.
window_r = window_r(:);
window_d = window_d(:).';
window = window_r .* window_d;

% Apply signal distortions without generating noise or adding interference.
%signal_all = all_imp(data, [], p, 0, false, enable_IQ_imbalance, ...
% enable_phase_noise, enable_ADC, false, true);
data_windowed = data .* window;

signal_range_fft = fft(data_windowed,NFFT_r,1);

signal_RD = fft(signal_range_fft,NFFT_d,2);

signal_RD = fftshift(signal_RD,2);

signal_RD = signal_RD(1:NFFT_r/2,:);

%% Process noise and interference
% Noise is already measured, so disable new noise generation in all_imp.
noise_all = all_imp(noise, [], p, 0, false, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference, true);

%%
noise_windowed = noise_all.* window;

noise_range_fft = fft(noise_windowed,NFFT_r,1);

noise_RD = fft(noise_range_fft,NFFT_d,2);

noise_RD = fftshift(noise_RD,2);

noise_RD = noise_RD(1:NFFT_r/2,:);

%% Measured Range-Doppler Cell SNR

[~,r_bin] = min(abs(range_axis-target_range));

[~,d_bin] = min(abs(velocity_axis-target_velocity));

signal_cell_power = abs(signal_RD(r_bin,d_bin))^2; %clean signal

noise_cell_power = mean(abs(noise_RD(:)).^2);% Calculate average noise power

SNR_RD_dB = 10*log10(signal_cell_power/noise_cell_power);
fprintf('SNR_RD_dB = %.2f dB\n', SNR_RD_dB);

end
