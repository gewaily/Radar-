
function [G_ideal_dB, Gr, Gd, G_total_dB] = fft_gain(window_r, window_d)

Ns = length(window_r);
Nc = length(window_d);

G_ideal = Ns*Nc;
G_ideal_dB = 10*log10(G_ideal);

Gr = sum(window_r)^2/sum(window_r.^2);

Gd = sum(window_d)^2/sum(window_d.^2);

G_total = Gr*Gd;

G_total_dB = 10*log10(G_total);

fprintf('Total integration gain = %.2f dB\n',G_total_dB);
end