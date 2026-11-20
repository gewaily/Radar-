% STEP3_ANGLE  Radar cube Ns x Nc x Nrx -> range, speed and angle of each target.
% Convention: v > 0 approaching; theta > 0 gives phase +pi*k*sin(theta) on antenna k.
addpath('params');
p = radar_params();

% Targets: [range m, speed m/s, angle deg, amplitude]
T = [ 30    5    0   1;
    60  -10   20   1;
    90   15  -35   1 ];

n = (0:p.Ns-1).';                          % fast time (column)
m = (0:p.Nc-1);                            % slow time (row)
k = reshape(0:p.Nrx-1, 1, 1, p.Nrx);       % antenna index along dim 3

x = zeros(p.Ns, p.Nc, p.Nrx);
for t = 1:size(T,1)
    R = T(t,1); v = T(t,2); th = T(t,3); a = T(t,4);
    fb = 2*p.S*R/p.c;
    fD = 2*v/p.lambda;
    x = x + a*exp(1j*(2*pi*(fb*n/p.fs + fD*m*p.Tc) + pi*k*sind(th)));
end

% --- Range and Doppler FFTs on every antenna ---
Xr  = fft(x .* hann(p.Ns), [], 1);
Xrd = fftshift(fft(Xr .* hann(p.Nc).', [], 2), 2);   % Ns x Nc x Nrx

% --- Axes ---
r_axis = (0:p.Ns-1) * p.fs/p.Ns * p.c/(2*p.S);
v_axis = (-p.Nc/2 : p.Nc/2-1)/(p.Nc*p.Tc) * p.lambda/2;
Nang   = 64;
ang_axis = asind((-Nang/2 : Nang/2-1)/(Nang/2));     % TODO: derive this line

% --- Find peaks in the RD map (simple, CFAR comes in Step 4) ---
P = sum(abs(Xrd).^2, 3);                   % power summed over antennas
Pw = P;
for t = 1:size(T,1)
    [~, idx] = max(Pw(:));
    [ir, id] = ind2sub(size(Pw), idx);

    % --- Angle FFT across antennas at this cell ---
    s  = squeeze(Xrd(ir, id, :));          % Nrx x 1 vector
    A  = fftshift(fft(s, Nang));
    [~, ia] = max(abs(A));

    fprintf('Target %d: R = %.1f m, v = %.2f m/s, angle = %.1f deg\n', ...
        t, r_axis(ir), v_axis(id), ang_axis(ia));

    % remove this peak (3x3 neighborhood... try larger if you see repeats)
    Pw(max(ir-3,1):min(ir+3,end), max(id-3,1):min(id+3,end)) = 0;
end

figure; plot(ang_axis, 20*log10(abs(A)/max(abs(A)))); grid on
xlabel('Angle (deg)'); ylabel('dB'); title('Angle spectrum of the last target');