
function p = radar_params()

%%\ Radar Parameters

% Carrier and FMCW parameters
p.fc = 77e9;              % Carrier frequency
p.B = 300e6;              % Chirp bandwidth
p.Tr = 40e-6;             % Chirp duration
p.Tc = p.Tr;              % Chirp repetition interval
p.S = p.B/p.Tr;           % Chirp slope

% ADC parameters
p.fs = 20e6;              % Sampling frequency
p.Ns = 800;               % Samples per chirp
p.Nc = 128;               % Chirps per frame

% Antenna parameters
p.Nrx = 4;                % Number of receivers

% Physical constants
p.c = 3e8;                % Speed of light
p.lambda = p.c/p.fc;      % Wavelength
p.d = p.lambda/2;         % RX antenna spacing

% Radar performance parameters
p.res = p.c/(2*p.B);      % Range resolution
p.vmax = p.lambda/(4*p.Tc); % Maximum unambiguous velocity

%%\ Target Parameters

p.R = [40 70 100];        % Target ranges (m)
p.Nt = length(p.R);       % Number of targets
p.v = [10 -15 -p.vmax];   % Target velocities (m/s)
p.A = [1 0.8 0.7];        % Target amplitudes

%%\ Display Radar Parameters

fprintf('Range resolution = %.2f m\n',p.res);
fprintf('Maximum velocity = %.2f m/s\n',p.vmax);

end


%[appendix]{"version":"1.0"}
%---
