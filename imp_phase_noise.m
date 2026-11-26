
function y = imp_phase_noise(x, sigma)
% Random-walk phase noise along fast time. sigma [rad/sample]; 0 = off.
phi = cumsum(sigma*randn(size(x,1), size(x,2)), 1);   % Ns x Nc, new walk per chirp
y = x .* exp(1j*phi);          % same LO noise on all antennas (implicit expansion)
end
