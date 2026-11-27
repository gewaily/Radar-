
p = radar_params();
SNR=0; %%inf

eps_=5; %%0
g=1.1; %%1

sigma=.01; %%0

n_bits=4;%%inf
v_fs=1; 

sir_db=0;
S_int=-p.S;
df0=5000;

numTrainingRange = 4;
numGuardRange = 2;
numTrainingDoppler = 4;
numGuardDoppler = 2;
numMaps=100;
Pfa = 1e-4;
N = 144;
alpha = N*(Pfa^(-1/N)-1);

%% [range, speed, angle]
T = [36   5 30 ;         
    30 -10 0 ];
A=[1 , .5];

[data ,antenna1 ,antenna2 ,antenna3 ,antenna4]=gen_rd_data(T,A);
[X, noise, signal_power, noise_power] = noise_f(antenna1, SNR);
A1 = imp_IQ_imbalance(X, g, eps_);
A1 = imp_phase_noise(A1, sigma);
A1 = imp_adc(A1, n_bits, v_fs);
A1 = imp_interference(A1, sir_db, S_int, df0);
[RD, RD_dB, range_axis, velocity_axis, X_doppler]  = range_doppler(A1);
plot_rd(RD_dB, range_axis, velocity_axis);
RD_power = RD.^2;

detections = cfar_ca_2d(RD_power, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha);

figure;

imagesc(10*log10(RD + eps));

axis xy;
colorbar;

xlabel('Doppler Bin');
ylabel('Range Bin');
title('Range-Doppler Map with 2D CFAR Detections');

hold on;

[row,col] = find(detections);

plot(col,row,'ro','MarkerSize',5);

for i=1:size(T,1)
    [ noise_RD, SNR_RD_dB] = process_signal_noise(X, noise, hann(p.Nc).', hann(p.Ns), 1024, 256, range_axis, velocity_axis, T(i,1), T(i,2),RD);
   
end
[G_ideal_dB, Gr, Gd, G_total_dB] = fft_gain(hann(p.Nc).', hann(p.Ns)); 
measured_Pfa = Detector_noiseonly_pfa(p, noise_power, hann(p.Ns), hann(p.Nc).', 256, 128, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha, numMaps)
