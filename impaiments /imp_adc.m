function y = imp_adc(x, n_bits, v_fs)
if nargin < 3 || isempty(v_fs)
    v_fs = 1.0;
end
if isinf(n_bits) || isempty(n_bits)
    y = x;
    return;
end
delta = (2 * v_fs) / (2 ^ n_bits);
xi = real(x);
xq = imag(x);
xi_q = delta * round(xi / delta);
xq_q = delta * round(xq / delta);
max_code = v_fs - delta;
min_code = -v_fs;
xi_out = min(max(xi_q, min_code), max_code);
xq_out = min(max(xq_q, min_code), max_code);
y = complex(xi_out, xq_out);
end

%[appendix]{"version":"1.0"}
%---
