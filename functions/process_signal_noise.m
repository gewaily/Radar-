function [signal_RD, noise_RD, SNR_RD_dB] = process_signal_noise(data, noise, window_r, window_d, NFFT_r, NFFT_d, range_axis, velocity_axis, target_range, target_velocity)

window = window_r*window_d;

%% Process Signal

signal_windowed = data .* window;

signal_range_fft = fft(signal_windowed,NFFT_r,1);

signal_RD = fft(signal_range_fft,NFFT_d,2);

signal_RD = fftshift(signal_RD,2);

signal_RD = signal_RD(1:NFFT_r/2,:);


%% Process Noise

noise_windowed = noise .* window;

noise_range_fft = fft(noise_windowed,NFFT_r,1);

noise_RD = fft(noise_range_fft,NFFT_d,2);

noise_RD = fftshift(noise_RD,2);

noise_RD = noise_RD(1:NFFT_r/2,:);


%% Measured Range-Doppler Cell SNR

[~,r_bin] = min(abs(range_axis-target_range));

[~,d_bin] = min(abs(velocity_axis-target_velocity));

signal_cell_power = abs(signal_RD(r_bin,d_bin))^2;

noise_cell_power = abs(noise_RD(r_bin,d_bin))^2;

SNR_RD_dB = 10*log10(signal_cell_power/noise_cell_power);

fprintf('Measured RD SNR = %.2f dB\n',SNR_RD_dB);

end