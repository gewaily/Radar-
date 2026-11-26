% STEP5_PN_RD  Before/after RD maps with phase noise.
addpath('params'); addpath('impairments'); rng(1);
p = radar_params();
%% Impairment function
function y = imp_phase_noise(x, sigma)
% Random-walk phase noise along fast time. sigma [rad/sample]; 0 = off.
phi = cumsum(sigma*randn(size(x,1), size(x,2)), 1);   % Ns x Nc, new walk per chirp
y = x .* exp(1j*phi);          % same LO noise on all antennas (implicit expansion)
end

n = (0:p.Ns-1).';  m = (0:p.Nc-1);
T = [40   5   1;          % strong: 40 m, +5 m/s
    46 -10  1e-1];       % weak: 6 m further, different speed, -60 dB
x = zeros(p.Ns, p.Nc);
for t = 1:size(T,1)
    fb = 2*p.S*T(t,1)/p.c;  fD = 2*T(t,2)/p.lambda;
    x = x + T(t,3)*exp(1j*2*pi*(fb*n/p.fs + fD*m*p.Tc));
end

rd = @(z) fftshift(fft(fft(z.*hann(p.Ns),[],1).*hann(p.Nc).',[],2),2);
r_axis = (0:p.Ns-1)*p.fs/p.Ns*p.c/(2*p.S);
v_axis = (-p.Nc/2:p.Nc/2-1)/(p.Nc*p.Tc)*p.lambda/2;
ref = max(max(abs(rd(x))));                  % ideal peak = 0 dB

sig = [0 0.01 0.05];
figure
for i = 1:3
    RD = rd(imp_phase_noise(x, sig(i)));
    subplot(1,3,i)
    imagesc(v_axis, r_axis, 20*log10(abs(RD)/ref)); axis xy
    clim([-100 0]); ylim([20 70]); title(sprintf('\\sigma = %g', sig(i)))
    xlabel('Speed (m/s)'); ylabel('Range (m)')
end
