function p = radar_params()
% RADAR_PARAMS  All constants for the 77 GHz FMCW radar (SI units).
% Single source of truth: every other function calls this, never hardcodes.

p.c   = 299792458;          % speed of light [m/s]
p.fc  = 77e9;               % carrier frequency [Hz]
p.B   = 300e6;              % sweep bandwidth [Hz]
p.Tr  = 40e-6;              % ramp (sampling) time [s]
p.Tc  = 50e-6;              % chirp repetition period [s]
p.fs  = 6.4e6;              % complex I/Q ADC rate [Hz]
p.Ns  = 256;                % samples per chirp
p.Nc  = 128;                % chirps per frame
p.Nrx = 4;                  % receive antennas, spaced lambda/2

% Derived
p.S      = p.B / p.Tr;      % chirp slope [Hz/s] = 7.5e12
p.lambda = p.c / p.fc;      % wavelength [m]
p.d      = p.lambda / 2;    % antenna spacing [m]

% Expected values from Step 0, for your tests
p.dR   = p.c / (2*p.B);                     % 0.5 m
p.Rmax = p.fs * p.c / (2*p.S);              % 128 m
p.vmax = p.lambda / (4*p.Tc);               % 19.5 m/s
p.dv   = p.lambda / (2*p.Nc*p.Tc);          % 0.30 m/s
end