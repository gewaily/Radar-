
function p = radar_params(N)

%% Radar Parameters

% Carrier and FMCW parameters
p.fc = 77e9;              % Carrier frequency
p.B = 300e6;              % Chirp bandwidth
p.Tr = 40e-6;             % Chirp duration
p.Tc = N*50e-6;              % Chirp repetition interval
p.S = p.B/p.Tr;           % Chirp slope

% ADC parameters
p.fs = 6.4e6;              % Sampling frequency
p.Ns = 256;               % Samples per chirp
p.Nc = 128;               % Chirps per frame

% Antenna parameters
p.Nrx = 4;                % Number of receivers

% Physical constants
p.c = 299792458;                % Speed of light
p.lambda = p.c/p.fc;      % Wavelength
p.d = p.lambda/2;         % RX antenna spacing

% Radar performance parameters
p.res = p.c/(2*p.B);      % Range resolution
p.vmax = p.lambda/(4*p.Tc); % Maximum unambiguous velocity


end
