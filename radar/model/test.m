
addpath('params');
p = radar_params();              % all constants in one struct
R1=40;
R2  = 40.6;                         % target range [m]
fb1 = 2*p.S*R1/p.c; % beat frequency [Hz]
fb2=  2*p.S*R2/p.c; 
n  = (0:p.Ns-1).';               % fast-time sample index
x  = exp(1j*2*pi*fb1*n/p.fs)+exp(1j*2*pi*fb2*n/p.fs);     % one chirp, one target, no noise

X = fft(x .* hann(p.Ns));        % TODO: why do we use a window?
r = (0:p.Ns-1).' * p.fs/p.Ns * p.c/(2*p.S);   % TODO: derive this line

plot(r, 20*log10(abs(X)/max(abs(X)))); grid on
xlabel('Range (m)'); 
ylabel('Magnitude (dB)');