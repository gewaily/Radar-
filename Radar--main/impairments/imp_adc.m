function y = imp_adc(x, n_bits, v_fs)
%Quantize complex I/Q samples to n_bits with full-scale clipping.

if nargin < 3 || isempty(v_fs)
    v_fs = 1.0;
end
if nargin < 2 || isempty(n_bits) || isinf(n_bits)
    y = x;
    return;
end

delta = (2 * v_fs) / (2^n_bits);

xi_clip = min(max(real(x), -v_fs), v_fs);
xq_clip = min(max(imag(x), -v_fs), v_fs);

xi_q = delta * round(xi_clip / delta);
xq_q = delta * round(xq_clip / delta);

min_code = -v_fs;
max_code = v_fs - delta;

xi_out = min(max(xi_q, min_code), max_code);
xq_out = min(max(xq_q, min_code), max_code);

y = complex(xi_out, xq_out);
end
