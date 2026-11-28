function [data_noisy, noise, signal_power, noise_power] = noise_f(data, SNR_sample_dB)

signal_power = mean(abs(data(:)).^2);

SNR_sample = 10^(SNR_sample_dB/10);

noise_power = signal_power/SNR_sample;

[Ns, Nc] = size(data);

noise = sqrt(noise_power/2) * (randn(Ns,Nc) + 1j*randn(Ns,Nc));

data_noisy = data + noise;

end