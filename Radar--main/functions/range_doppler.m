%function takes the cube and generates a range-doppler mab RD_dB 
function [RD, RD_dB, range_axis, velocity_axis, X_doppler] = range_doppler(x,p)
lambda = p.c / p.fc;
wr = hann(p.Ns);
wd = hann(p.Nc).';

% Extend windows to 3-D dimensions
wr = reshape(wr,p.Ns,1,1);
wd = reshape(wd,1,p.Nc,1);

x_windowed = x .* wr .* wd;

% Range FFT

X_range = fft(x_windowed,p.Ns,1);

% Doppler FFT

X_doppler = fft(X_range,p.Nc,2);

X_doppler = fftshift(X_doppler,2);

% Create Range and Velocity Axes

range_axis = (0:p.Ns-1).' * p.fs/p.Ns * p.c/(2*p.S);

fd_axis = (-p.Nc/2:p.Nc/2-1)/(p.Nc*p.Tc);

velocity_axis = fd_axis * lambda/2;
G_coh = sum(wr(:)) * sum(wd(:));

RD = abs(X_doppler(:,:,1))/G_coh;

RD_dB = 20*log10(RD/max(RD(:)) + eps);
end

