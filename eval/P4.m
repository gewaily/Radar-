clear;
clc;
close all;

%%\ Radar Parameters
p = radar_params();

%%\ Target Parameters

% Each row contains [Range (m), Velocity (m/s)]

targets = [
    30,   5;
    50,  -8;
    70,  12
];

R = targets(:,1).';
v = targets(:,2).';

Nt = length(R);

A = [1 0.8 0.7];

%%\ Time Vectors

n = (0:p.Ns-1).';
tn = n/p.fs;

m = 0:p.Nc-1;
tc = m*p.Tc;

%%\ FMCW Transmitted Chirp

t = (0:999)*p.Tr/1000;
f_ch = p.fc + p.S*t;

stx = cos(2*pi*(p.fc*t + (p.S/2)*t.^2));

%%\ Baseband I-Q Signal

fs_iq = 1e9;
tn_iq = (0:round(p.Tr*fs_iq)-1)/fs_iq;
stxn_bb = exp(1j*pi*p.S*tn_iq.^2);

%%\ FMCW Figures

figure; %[output:9b8afea5]
plot(t*1e6,f_ch*1e-9); %[output:9b8afea5]
xlabel('Time (\mus)'); %[output:9b8afea5]
ylabel('Frequency (GHz)'); %[output:9b8afea5]
title('FMCW Frequency vs Time'); %[output:9b8afea5]
grid on; %[output:9b8afea5]

figure; %[output:72cebc65]
plot(t*1e6,stx); %[output:72cebc65]
xlabel('Time (\mus)'); %[output:72cebc65]
ylabel('Amplitude'); %[output:72cebc65]
title('Transmitted FMCW Chirp'); %[output:72cebc65]
grid on; %[output:72cebc65]

figure; %[output:926c90fa]

subplot(2,1,1); %[output:926c90fa]
plot(tn_iq*1e6,real(stxn_bb)); %[output:926c90fa]
title('In-phase (I)'); %[output:926c90fa]
xlabel('Time (\mus)'); %[output:926c90fa]
ylabel('Amplitude'); %[output:926c90fa]
grid on; %[output:926c90fa]
xlim([0 4]); %[output:926c90fa]

subplot(2,1,2); %[output:926c90fa]
plot(tn_iq*1e6,imag(stxn_bb)); %[output:926c90fa]
title('Quadrature (Q)'); %[output:926c90fa]
xlabel('Time (\mus)'); %[output:926c90fa]
ylabel('Amplitude'); %[output:926c90fa]
grid on; %[output:926c90fa]
xlim([0 4]); %[output:926c90fa]

%%\ Multiple Targets: De-chirped Signal Generation

data = complex(zeros(p.Ns,p.Nc));

for k = 1:Nt

    fb = 2*p.S*R(k)/p.c;
    fD = 2*v(k)/p.lambda;

    target_signal = A(k)*exp(1j*2*pi*fb*tn) .* exp(1j*2*pi*fD*tc);

    data = data + target_signal;

end

%%\ Gaussian Noise - Step 4(a)

SNR_sample_dB = 0;

signal_power = mean(abs(data(:)).^2);

SNR_sample = 10^(SNR_sample_dB/10);

noise_power = signal_power/SNR_sample;

noise = sqrt(noise_power/2) * (randn(p.Ns,p.Nc) + 1j*randn(p.Ns,p.Nc));

data_noisy = data + noise;

%%\ Windowing
window_r = hann(p.Ns);
window_d = hann(p.Nc).';

%%\ Range and Doppler FFT Parameters
NFFT_r = 1024;
NFFT_d = 256;

%%\ Process Noisy Signal
data_windowed = data_noisy .* (window_r*window_d);

%%\ Range FFT

range_fft = fft(data_windowed,NFFT_r,1);

%%\ Doppler FFT

RD = fft(range_fft,NFFT_d,2);

RD = fftshift(RD,2);

%%\ Range and Velocity Axes

f_range = (0:NFFT_r/2-1)*p.fs/NFFT_r;

range_axis = f_range*p.c/(2*p.S);

f_doppler = (-NFFT_d/2:NFFT_d/2-1)/(NFFT_d*p.Tc);

velocity_axis = f_doppler*p.lambda/2;

%%\ Positive Range Frequencies

RD_positive = RD(1:NFFT_r/2,:);

%%\ Normalize Range-Doppler Magnitude

RD_dB = 20*log10(abs(RD_positive)/max(abs(RD_positive(:))) + eps);

%%\ Range-Doppler Map

figure; %[output:919bc867]

imagesc(velocity_axis,range_axis,RD_dB); %[output:919bc867]

axis xy; %[output:919bc867]
xlabel('Velocity (m/s)'); %[output:919bc867]
ylabel('Range (m)'); %[output:919bc867]
title('FMCW Range-Doppler Map'); %[output:919bc867]
colorbar; %[output:919bc867]
clim([-50 0]); %[output:919bc867]
ylim([0 130]); %[output:919bc867]

hold on; %[output:919bc867]

xline(p.vmax,'w--','+Vmax'); %[output:919bc867]
xline(-p.vmax,'w--','-Vmax'); %[output:919bc867]

%%\ Range Profile

range_profile = sum(abs(range_fft(1:NFFT_r/2,:)),2);

range_profile = range_profile/max(range_profile);

figure; %[output:2016446f]

plot(range_axis,20*log10(range_profile + eps)); %[output:2016446f]

xlabel('Range (m)'); %[output:2016446f]
ylabel('Magnitude (dB)'); %[output:2016446f]
title('Range Profile'); %[output:2016446f]
grid on; %[output:2016446f]

xlim([0 130]); %[output:2016446f]

%%\ Doppler Profile

[~,range_bin] = min(abs(range_axis-R(1)));

doppler_profile = abs(RD_positive(range_bin,:));

doppler_profile = doppler_profile/max(doppler_profile);

figure; %[output:80098f75]

plot(velocity_axis,20*log10(doppler_profile + eps)); %[output:80098f75]

xlabel('Velocity (m/s)'); %[output:80098f75]
ylabel('Magnitude (dB)'); %[output:80098f75]
title('Doppler Profile at First Target Range'); %[output:80098f75]
grid on; %[output:80098f75]

%%\ Display Target Information

fprintf('\nTarget information:\n'); %[output:9c85ce1c]

for k = 1:Nt %[output:group:80253f28]

    fb = 2*p.S*R(k)/p.c;
    fD = 2*v(k)/p.lambda;

    % Doppler aliasing

    fD_alias = mod(fD + 1/(2*p.Tc),1/p.Tc) ...
        - 1/(2*p.Tc);

    v_alias = fD_alias*p.lambda/2;

    fprintf('\nTarget %d\n',k); %[output:90c0d54c] %[output:164affc0] %[output:5fbda3cc]
    fprintf('Actual range = %.2f m\n',R(k)); %[output:2463b64e] %[output:476aa6c8] %[output:38183092]
    fprintf('Beat frequency = %.2f MHz\n',fb/1e6); %[output:55233156] %[output:10f767f8] %[output:447d51ae]
    fprintf('Actual velocity = %.2f m/s\n',v(k)); %[output:77221650] %[output:953e7dc9] %[output:835da1c9]
    fprintf('Doppler frequency = %.2f kHz\n',fD/1e3); %[output:18f32673] %[output:3ff79a54] %[output:412cdca8]
    fprintf('Measured velocity = %.2f m/s\n',v_alias); %[output:7b45d2c7] %[output:2e7074e5] %[output:1edd7ab5]

end %[output:group:80253f28]

%%\ Predicted FFT Integration Gain

G_ideal = p.Ns*p.Nc;
G_ideal_dB = 10*log10(G_ideal);

Gr = sum(window_r)^2/sum(window_r.^2);

Gd = sum(window_d)^2/sum(window_d.^2);

G_total = Gr*Gd;

G_total_dB = 10*log10(G_total);

fprintf('\nRange window gain = %.2f\n',Gr); %[output:77551277]
fprintf('Doppler window gain = %.2f\n',Gd); %[output:8934a67b]
fprintf('Total integration gain = %.2f dB\n',G_total_dB); %[output:00ac3f57]

%%\ Process Signal Only

signal_windowed = data .* (window_r*window_d);

signal_range_fft = fft(signal_windowed,NFFT_r,1);

signal_RD = fft(signal_range_fft,NFFT_d,2);

signal_RD = fftshift(signal_RD,2);

signal_RD = signal_RD(1:NFFT_r/2,:);

%%\ Process Noise Only

noise_windowed = noise .* (window_r*window_d);

noise_range_fft = fft(noise_windowed,NFFT_r,1);

noise_RD = fft(noise_range_fft,NFFT_d,2);

noise_RD = fftshift(noise_RD,2);

noise_RD = noise_RD(1:NFFT_r/2,:);

%%\ Measured Range-Doppler Cell SNR

[~,r_bin] = min(abs(range_axis-R(1)));

[~,d_bin] = min(abs(velocity_axis-v(1)));

signal_cell_power = abs(signal_RD(r_bin,d_bin))^2;

noise_cell_power = abs(noise_RD(r_bin,d_bin))^2;

SNR_RD_dB = 10*log10(signal_cell_power/noise_cell_power);

fprintf('Measured RD SNR = %.2f dB\n',SNR_RD_dB); %[output:866b393e]

%%\ 2D CA-CFAR

RD_power = abs(RD_positive).^2;

numTrainingRange = 4;
numGuardRange = 2;

numTrainingDoppler = 4;
numGuardDoppler = 2;

Pfa = 1e-4;

N = 144;

alpha = N*(Pfa^(-1/N)-1);

detections_2D = cfar_ca_2d(RD_power, ... %[output:group:84e452a9] %[output:081c3415]
    numTrainingRange,numGuardRange, ... %[output:081c3415]
    numTrainingDoppler,numGuardDoppler,alpha); %[output:group:84e452a9] %[output:081c3415]

%%\ Plot 2D CFAR Results

figure;

imagesc(10*log10(RD_power + eps));

axis xy;
colorbar;

xlabel('Doppler Bin');
ylabel('Range Bin');
title('Range-Doppler Map with 2D CFAR Detections');

hold on;

[row,col] = find(detections_2D);

plot(col,row,'ro','MarkerSize',5);

numDetections = sum(detections_2D(:));

fprintf('\nNumber of detected cells: %d\n',numDetections);

%%\ Detections per Doppler Bin

detectionsPerDoppler = sum(detections_2D,1);

figure;

stem(detectionsPerDoppler);

xlabel('Doppler Bin');
ylabel('Number of Detected Range Cells');
title('Detections per Doppler Bin');
grid on;

%%\ Expected Doppler Bins

for k = 1:Nt

    fD = 2*v(k)/p.lambda;

    dopplerBin = fD/(1/(p.Nc*p.Tc));

    fprintf(['Target %d: Doppler frequency = %.2f Hz, ' ...
        'bin offset = %.2f\n'],k,fD,dopplerBin);

end


