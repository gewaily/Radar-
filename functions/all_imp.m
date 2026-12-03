function [A1, X_doppler, row, col, range_axis, velocity_axis,RD_power]=all_imp(antenna1,T,p,SNR_inp,enable_noise,enable_IQ_imbalance,enable_phase_noise,enable_ADC,enable_interference)
%SNR_inp=-2; %%inf

eps_=deg2rad(5); %%0
g=1.012; %%1

sigma=.01; %%0

n_bits=4;%%inf
v_fs = 4*sqrt(mean(abs(antenna1(:)).^2)/2); 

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


if (enable_noise)
    [X, noise, signal_power, noise_power] = noise_f(antenna1, SNR_inp);
else 
   X=antenna1;
    A1=X;  
end 
 
if (enable_IQ_imbalance)    
A1 = imp_IQ_imbalance(X, g, eps_);
end

if(enable_phase_noise)
A1 = imp_phase_noise(A1, sigma);
end

if(enable_ADC)
A1 = imp_adc(A1, n_bits, v_fs);
end 

if(enable_interference)
A1 = imp_interference(A1, sir_db, S_int, df0,p);
end 

[RD, RD_dB, range_axis, velocity_axis, X_doppler]  = range_doppler(A1,p);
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
    [ noise_RD, SNR_RD_dB] = process_signal_noise( noise, hann(p.Nc).', hann(p.Ns), 1024, 256, range_axis, velocity_axis, T(i,1), T(i,2),RD);

end
[G_ideal_dB, Gr, Gd, G_total_dB] = fft_gain(hann(p.Nc).', hann(p.Ns)); 
%%measured_Pfa = Detector_noiseonly_pfa(p, noise_power, hann(p.Ns), hann(p.Nc).', 256, 128, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha, numMaps); %%Old version 

numRuns = 10;
Pfa_results = zeros(1, numRuns);

for run = 1:numRuns
    fprintf('\nValidation run %d of %d\n', run, numRuns);

    Pfa_results(run) = Detector_noiseonly_pfa(p, noise_power, hann(p.Ns), hann(p.Nc).', 256, 128, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha, numMaps);
end

average_Pfa = mean(Pfa_results);

fprintf('\n FINAL PFA RESULTS \n');
disp('Individual Pfa results:');
disp(Pfa_results);

fprintf('Average measured Pfa = %.6g\n', average_Pfa);
fprintf('Design Pfa = %.6g\n', Pfa);
