function unique_targets = Frame(T, sigma, p, C, SNR_inp, enable_noise, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference, quiet)
SNR_inp=0;
enable_noise=1;
enable_IQ_imbalance=1;
enable_phase_noise=1;
enable_ADC=1;
enable_ADC=1;
enable_interference=1;
quiet=0;

[~, antenna1, antenna2, antenna3, antenna4] = gen_rd_data(T, sigma, p, C);
[~, X_doppler1, row1, col1, ~, ~, RD1] = all_imp(antenna1, T, p, SNR_inp, enable_noise, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference, quiet);
[~, X_doppler2, row2, col2, ~, ~, RD2] = all_imp(antenna2, T, p, SNR_inp, enable_noise, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference, quiet);
[~, X_doppler3, row3, col3, ~, ~, RD3] = all_imp(antenna3, T, p, SNR_inp, enable_noise, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference, quiet);
[~, X_doppler4, row4, col4, range_axis, velocity_axis, RD4] = all_imp(antenna4, T, p, SNR_inp, enable_noise, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference, quiet);
Cube = cat(3, X_doppler1, X_doppler2, X_doppler3, X_doppler4);
[~, row, col, unique_targets] = angle_estimation_noisy(row1, col1, row2, col2, row3, col3, row4, col4, Cube, range_axis, velocity_axis, ~quiet);

RD = (RD1 + RD2 + RD3 + RD4)/4;

Power = zeros(size(row));
for i = 1:size(row, 2) 
    Power(i) = RD(row(i), col(i));
end
unique_targets = cat(2, unique_targets, Power.');
end
