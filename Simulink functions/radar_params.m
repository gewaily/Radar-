function p = radar_params(N) %#codegen
% 77 GHz FMCW Automotive Radar Parameters (Milestone 1 & 2)

if nargin < 1
    N = 1;
end

% Carrier and FMCW parameters
p.fc = 77e9;                % Carrier frequency [Hz]
p.B  = 300e6;               % Chirp bandwidth [Hz]
p.Tr = 40e-6;               % Chirp duration [s]
p.Tc = N * 50e-6;           % Chirp repetition interval [s]
p.S  = p.B / p.Tr;          % Chirp slope [Hz/s]

% ADC parameters
p.fs = 6.4e6;               % Sampling frequency [Hz]
p.Ns = 256;                 % Samples per chirp
p.Nc = 128;                 % Chirps per frame

% Antenna parameters
p.Nrx = 4;                  % Number of RX antennas

% Physical constants
p.c      = 299792458;       % Speed of light [m/s]
p.lambda = p.c / p.fc;      % Wavelength [m]
p.d      = p.lambda / 2;    % RX antenna spacing [m]

% Radar performance parameters
p.res  = p.c / (2 * p.B);        % Range resolution [m]
p.vmax = p.lambda / (4 * p.Tc);  % Maximum unambiguous velocity [m/s]

%simulink parameters
p.num_targets = 4;
end
