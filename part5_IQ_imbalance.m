%% Impairment 2: IQ imbalance  (before / after RD map)
p = radar_params();

%% Target: one target with range and speed
R   = 40;                       % target range [m]
v   = 5;                        % target speed [m/s]
amp = 1;                        % amplitude

fb = 2*p.S*R/p.c;
fD = 2*v/p.lambda;
n  = (0:p.Ns-1).';
m  = 0:p.Nc-1;

x = zeros(p.Ns, p.Nc);
for k = 1:numel(R)
    x = x + amp(k)*exp(1j*2*pi*(fb(k)*n/p.fs + fD(k)*m*p.Tc));
end

%% Impairment
g     = 1.1;                   % gain error     (1 = perfect)
eps_  = deg2rad(5);            % phase error    (0 = perfect)
x_bad = imp_iq_imbalance(x, g, eps_);

%% RD maps
RD0 = rd_map(x,     p);
RD1 = rd_map(x_bad, p);
ref = max(abs(RD0(:)));

figure
subplot(1,2,1); plot_rd(RD0, ref, p); title('Before: ideal')
subplot(1,2,2); plot_rd(RD1, ref, p); title('After: IQ imbalance')

% mark where the ghosts should be: (-speed, max_range - range)
R_max = p.fs*p.c/(2*p.S);
hold on; plot(-v, R_max - R, 'wo', 'MarkerSize', 14)

%% Impairment function
function y = imp_iq_imbalance(x, g, eps_)
y = real(x) + 1j*g*(sin(eps_)*real(x) + cos(eps_)*imag(x));
end


%% ---------------- helper functions ----------------
function RD = rd_map(x, p)
X  = fft(x .* hann(p.Ns), [], 1);                  % range FFT (columns)
RD = fftshift(fft(X .* hann(p.Nc).', [], 2), 2);   % Doppler FFT (rows)
end

function plot_rd(RD, ref, p)
r  = (0:p.Ns-1) * p.fs/p.Ns * p.c/(2*p.S);                 % range [m]
vx = (-p.Nc/2 : p.Nc/2-1) / (p.Nc*p.Tc) * p.lambda/2;      % speed [m/s]
imagesc(vx, r, 20*log10(abs(RD)/ref + eps));
axis xy; colorbar; caxis([-80 0])
xlabel('Speed (m/s)'); ylabel('Range (m)')
end