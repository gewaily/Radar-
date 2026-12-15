function [RD_cube, RD_dB, range_axis, velocity_axis, X_doppler] = range_doppler_sl(x, p) %#codegen
% Fixed-size 2D Range-Doppler FFT for Simulink (256 x 128 x 4 complex cube)
% Inputs:
%   x             - 256 x 128 x 4 complex double baseband cube
%   p             - RadarParamsBus struct from radar_params()
% Outputs:
%   RD_cube       - 256 x 128 x 4 double normalized magnitude per antenna
%   RD_dB         - 256 x 128 double normalized dB map (antenna 1)
%   range_axis    - 256 x 1 double [m]
%   velocity_axis - 1 x 128 double [m/s]
%   X_doppler     - 256 x 128 x 4 complex double 2D FFT cube (fftshifted)

Ns = 256;
Nc = 128;

lambda = p.c / p.fc;
wr = reshape(hann(Ns), Ns, 1, 1);
wd = reshape(hann(Nc).', 1, Nc, 1);

x_windowed = x .* wr .* wd;

X_range   = fft(x_windowed, Ns, 1);
X_doppler = fftshift(fft(X_range, Nc, 2), 2);

range_axis    = (0:(Ns - 1)).' * (p.fs / Ns) * (p.c / (2 * p.S));
fd_axis       = (-Nc/2 : Nc/2 - 1) / (Nc * p.Tc);
velocity_axis = fd_axis * (lambda / 2);

G_coh   = sum(wr(:)) * sum(wd(:));
RD_cube = abs(X_doppler) / G_coh;
RD1     = RD_cube(:, :, 1);
RD_dB   = 20 * log10(RD1 / (max(RD1(:)) + eps) + eps);
end
