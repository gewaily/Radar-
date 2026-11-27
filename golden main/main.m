
p = radar_params();
SNR=0; %%inf

eps_=5; %%0
g=1.1; %%1

sigma=0.01; %%0

n_bits=4;%%inf
v_fs=1; 

sir_db=20;
S_int=-p.s;
df0=0;

numTrainingRange = 4;
numGuardRange = 2;
numTrainingDoppler = 4;
numGuardDoppler = 2;
Pfa = 1e-4;
N = 144;
alpha = N*(Pfa^(-1/N)-1);

%% [range, speed, angle]
T = [36   5 30 ;         
    30 -10 0 ];
A=[1 , 1e-1]

[data ,antenna1 ,antenna2 ,antenna3 ,antenna4]=gen_rd_data(T,A);
[A1_N, noise, signal_power, noise_power] = noise_f(antenna1, SNR)
A1_iq = imp_iq_imbalance(A1_N, g, eps_);
A1_PN = imp_phase_noise(x, sigma);
A1_adc = imp_adc(A1_PN, n_bits, v_fs)
y = imp_interference(A1_adc, sir_db, S_int, df0)
[RD, RD_dB, range_axis, velocity_axis, X_doppler]  = range_doppler(y);
plot_rd(RD_dB, range_axis, velocity_axis);
detections = cfar_ca_2d(RD, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha);

figure;

imagesc(10*log10(RD + eps));

axis xy;
colorbar;

xlabel('Doppler Bin');
ylabel('Range Bin');
title('Range-Doppler Map with 2D CFAR Detections');

hold on;

[row,col] = find(detections_2D);

plot(col,row,'ro','MarkerSize',5);
