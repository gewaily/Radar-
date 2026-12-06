
function measured_Pfa = Detector_noiseonly_pfa(p, noise_power, window_r, window_d, NFFT_r, NFFT_d, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha, numMaps)

totalFalseAlarms = 0;


% Number of cells in the Range-Doppler map
numRows = NFFT_r;
numCols = NFFT_d;

% Number of valid CUTs per map
rangeMargin = numTrainingRange + numGuardRange;
dopplerMargin = numTrainingDoppler + numGuardDoppler;

testedCellsPerMap = (numRows - 2*rangeMargin) * (numCols - 2*dopplerMargin);

rng('shuffle');  % to avoid having same pfa here results will very each time its called then in main shall average values

for k = 1:numMaps

    if mod(k,10) == 0
        fprintf('Processing map %d of %d\n', k, numMaps);
    end

    % Generate independent complex Gaussian noise
    noise_test = sqrt(noise_power/2) * (randn(p.Ns,p.Nc) + 1j*randn(p.Ns,p.Nc));

    % Ensure correct window dimensions
    window_r = window_r(:);
    window_d = window_d(:).';

    % Apply windowing
    noise_windowed = noise_test .* (window_r * window_d);

    % Range FFT
    noise_range_fft = fft(noise_windowed,NFFT_r,1);

    % Doppler FFT
    noise_RD_test = fft(noise_range_fft,NFFT_d,2);
    noise_RD_test = fftshift(noise_RD_test,2);

    % Convert to linear power
    noise_power_test = abs(noise_RD_test).^2;

    % Apply 2D CA-CFAR
    noise_detections = cfar_ca_2d(noise_power_test, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha);

    % Count false alarms
    totalFalseAlarms = totalFalseAlarms + sum(noise_detections(:));

end

% Calculate measured Pfa
totalTestedCells = numMaps * testedCellsPerMap;
measured_Pfa = totalFalseAlarms / totalTestedCells;

fprintf('\n----- CFAR VALIDATION -----\n');
fprintf('Noise maps = %d\n', numMaps);
fprintf('Tested cells per map = %d\n', testedCellsPerMap);
fprintf('Total false alarms = %d\n', totalFalseAlarms);
fprintf('Total tested cells = %d\n', totalTestedCells);
fprintf('Measured Pfa = %.6g\n', measured_Pfa);
fprintf('Design Pfa = %.6g\n', 1e-4);
fprintf('Pfa ratio = %.4f\n', measured_Pfa/1e-4);

end

