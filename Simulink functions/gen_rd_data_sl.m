function x = gen_rd_data_sl(targets, sigma,num_targets, C, p) %#codegen
% Fixed-size FMCW radar cube generator for Simulink (256 x 128 x 4 complex)
% Inputs:
%   targets     - MAX_TARGETS x 3 double: [range(m), speed(m/s), angle(deg)]
%   sigma       - MAX_TARGETS x 1 double: target RCS [m^2]
%   num_targets - scalar (double/uint32): number of active rows in targets
%   C           - scalar double: radar constant Pt*Gt*Gr*lambda^2/(4*pi)^3
%   p           - RadarParamsBus struct from radar_params()
% Output:
%   x           - 256 x 128 x 4 complex double baseband beat-signal cube

%Ns  = 256;
%Nc  = 128;
%Nrx = 4;

x    = complex(zeros(p.Ns, p.Nc, p.Nrx));
slow = 0:(p.Nc - 1);                       % 1 x Nc
fast = (0:(p.Ns - 1)).';                   % Ns x 1
ant  = reshape(0:(p.Nrx - 1), 1, 1, p.Nrx);  % 1 x 1 x Nrx

maxT = size(targets, 1);
for index = 1:maxT
    if index <= num_targets && targets(index, 1) > 0
        R     = targets(index, 1);
        v     = targets(index, 2);
        theta = targets(index, 3);

        Pr = (C * sigma(index)) / (R^4);
        A  = sqrt(Pr);

        delta_w = pi * ant * sind(theta);
        fd      = 2 * v * p.fc / p.c;
        fb      = 2 * p.S * R / p.c;

        phase = 2 * pi * fb * fast / p.fs + 2 * pi * fd * slow * p.Tc + delta_w;
        x = x + A * exp(1j * phase);
    end
end
end
