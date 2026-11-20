% STEP2_RD_MAP  Many chirps, 3 targets -> range-Doppler map.
% Convention: v > 0 = target approaching the radar (positive Doppler).
addpath('params');
p = radar_params();

% Targets: [range m, speed m/s, amplitude]
T = [ 30   5   1;
    60  -10  1;
    90   15  1 
    45   22  1];

n = (0:p.Ns-1).';            % fast-time index (column)
m = (0:p.Nc-1);              % slow-time index (row)

x = zeros(p.Ns, p.Nc);
for k = 1:size(T,1)
    R = T(k,1);  v = T(k,2);  a = T(k,3);
    fb = 2*p.S*R/p.c;        % beat frequency
    fD = 2*v/p.lambda;       % Doppler frequency
    x = x + a * exp(1j*2*pi*(fb*n/p.fs + fD*m*p.Tc));   % Ns x Nc via implicit expansion
end

% --- Range FFT (along columns) ---
Xr = fft(x .* hann(p.Ns), [], 1);            % TODO: why window here?

% --- Doppler FFT (along rows), zero speed in the middle ---
Xrd = fftshift(fft(Xr .* hann(p.Nc).', [], 2), 2);

% --- Axes ---
r_axis = (0:p.Ns-1) * p.fs/p.Ns * p.c/(2*p.S);   % range [m]
fD_axis = (-p.Nc/2 : p.Nc/2-1) / (p.Nc*p.Tc);    % Doppler freq [Hz]
v_axis  = fD_axis * p.lambda/2;                  % TODO: derive this line

% --- Plot (only the first Ns/2... see hint 1) ---
RD = 20*log10(abs(Xrd) / max(abs(Xrd(:))));
imagesc(v_axis, r_axis, RD);
axis xy; colorbar; clim([-80 0]);      % use caxis([-80 0]) on older MATLAB
xlabel('Speed (m/s)'); ylabel('Range (m)'); title('Range-Doppler map');