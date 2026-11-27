function y = imp_interference(x, sir_db, S_int, df0)
%Add a cross-chirp interfering radar burst inside ADC window
%with slope S_int [Hz/s] and initial offset df0 [Hz] at specified SIR [dB]
p = radar_params();

if nargin < 3 || isempty(sir_db) || isinf(sir_db)
    y = x;
    return;
end
if nargin < 2 || isempty(p)
    p = radar_params();
end
if nargin < 4 || isempty(S_int)
    S_int = -p.S;
end
if nargin < 5 || isempty(df0)
    df0 = 0;
end

[Ns, Nc, Nrx] = size(x);
t_fast = (0:Ns-1).' / p.fs;

sig_power = mean(abs(x(:)).^2);
if sig_power == 0
    sig_power = 1.0;
end

amp_int     = sqrt(sig_power * 10^(-sir_db / 10));
interf_cube = zeros(Ns, Nc, Nrx);
slope_diff  = S_int - p.S;

for m = 1:Nc
    t_offset   = mod((m - 1) * 0.37 * p.Tr, p.Tr) - 0.5 * p.Tr;
    dt         = t_fast - t_offset;
    f_inst     = df0 + slope_diff * dt;
    phase_inst = 2 * pi * (df0 * dt + 0.5 * slope_diff * dt.^2);
    in_window = (t_fast >= 0) & (t_fast < p.Tr) & (abs(f_inst) <= (p.fs / 2));
    burst     = amp_int * exp(1j * phase_inst) .* in_window;

    phase_chirp = exp(1j * 2 * pi * rand());
    for rx = 1:Nrx
        interf_cube(:, m, rx) = burst * phase_chirp;
    end
end

y = x + interf_cube;
end
