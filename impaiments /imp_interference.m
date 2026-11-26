function y = imp_interference(x, p, sir_db, S_int, df0)
if isinf(sir_db) || isempty(sir_db)
    y = x;
    return;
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
amp_int = sqrt(sig_power * 10^(-sir_db / 10));
interf_cube = zeros(Ns, Nc, Nrx);
slope_diff = S_int - p.S;
for m = 1:Nc
    t_offset = mod((m - 1) * 0.37 * p.Tr, p.Tr) - 0.5 * p.Tr;
    f_inst = df0 + slope_diff * (t_fast - t_offset);
    phase_inst = 2 * pi * (df0 * (t_fast - t_offset) + 0.5 * slope_diff * (t_fast - t_offset).^2);
    in_band = abs(f_inst) <= (p.fs / 2);
    burst = amp_int * exp(1j * phase_inst) .* in_band;
    for rx = 1:Nrx
        rx_phase = exp(1j * 2 * pi * rand());
        interf_cube(:, m, rx) = burst * rx_phase;
    end
end
y = x + interf_cube;
end

%[appendix]{"version":"1.0"}
%---
