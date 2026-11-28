function y = imp_IQ_imbalance(x, g, eps_)
y = real(x) + 1j*g*(sin(eps_)*real(x) + cos(eps_)*imag(x));
end


function y_corrected = compensate_IQ_imbalance(y_bad, g, eps_)
I_bad = real(y_bad);
Q_bad = imag(y_bad);

% Recover original I component
I_corrected = I_bad;

% Recover original Q component
Q_corrected = (Q_bad/g - I_bad*sin(eps_)) / cos(eps_);

% Reconstruct corrected complex signal
y_corrected = I_corrected + 1j*Q_corrected;
end
