function p = radar_params(N) %#codegen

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
p.Pt=.1;
p.Gt=10;
p.Gr=10;

%simulink parameters
p.SNR_inp=100;%0;
p.num_targets = 4;
p.SIR_db = Inf;%0;
p.SIR_int = -p.S;
p.V_fs = 1;
p.dfo = 5000;
p.eps = 0;%deg2rad(5);
p.g = 1; %1.012;
p.n_bits =16;
p.sigma = 0;%0.01;
p.Radar_C = p.Pt*p.Gt*p.Gr*((p.lambda)^2)/ (((4*pi)^3));
p.Sigma = [10;10;10;10;0;0;0;0;0;0];
p.Targets = [29 10 0;
             65 -12 20;
             90 5 -35; 
             60 10 60;
            0 0 0;0 0 0;0 0 0;0 0 0;0 0 0;0 0 0];
p.Constant4 = 0;
p.G=392;
end
