
%% [range, speed, angle ,Amplitude]
eps_=5; %%0
g=1.1; %%1

sigma=0.01; %%0

SNR=0;

numTrainingRange = 4;
numGuardRange = 2;
numTrainingDoppler = 4;
numGuardDoppler = 2;
Pfa = 1e-4;
N = 144;
alpha = N*(Pfa^(-1/N)-1);

T = [36   5 30 ;         
    30 -10 0 ];
A=[1 , 1e-1]

[data ,antenna1 ,antenna2 ,antenna3 ,antenna4]=gen_rd_data(T,A);
[A1_N, noise, signal_power, noise_power] = noise_f(antenna1, SNR)
A1_iq = imp_iq_imbalance(A1_N, g, eps_);
y = imp_phase_noise(x, sigma);

[RD, RD_dB, range_axis, velocity_axis, X_doppler]  = range_doppler(y);
plot_rd(RD_dB, range_axis, velocity_axis);
detections = cfar_ca_2d(RD, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha);

