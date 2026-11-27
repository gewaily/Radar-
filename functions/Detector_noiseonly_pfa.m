
function measured_Pfa = Detector_noiseonly_pfa(p, noise_power, window_r, window_d, NFFT_r, NFFT_d, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha, numMaps)

totalFalseAlarms = 0;

% Number of cells actually tested per noise map
numRows = NFFT_r/2;
numCols = NFFT_d;

testedCellsPerMap = (numRows - 2*(numTrainingRange + numGuardRange)) * (numCols - 2*(numTrainingDoppler + numGuardDoppler));

rng(1);

for k = 1:numMaps

    if mod(k,10) == 0
        fprintf('Processing map %d of %d\n',k,numMaps);  % test 34an law got stuck 
    end

    % Generate independent complex Gaussian noise
    noise_test = sqrt(noise_power/2) * (randn(p.Ns,p.Nc) + 1j*randn(p.Ns,p.Nc));

    window = window_r.*window_d;
    noise_windowed = noise_test .* window;

    % Range FFT
    noise_range_fft = fft(noise_windowed,NFFT_r,1);

    % Doppler FFT
    noise_RD_test = fft(noise_range_fft,NFFT_d,2);
    noise_RD_test = fftshift(noise_RD_test,2);

    % Keep positive range frequencies
    noise_RD_test = noise_RD_test(1:NFFT_r/2,:);

    % Convert to linear power
    noise_power_test = abs(noise_RD_test).^2;

    % Apply 2D CA-CFAR
    noise_detections = cfar_ca_2d(noise_power_test,numTrainingRange,numGuardRange,numTrainingDoppler,numGuardDoppler,alpha);

    % Count false alarms
    totalFalseAlarms = totalFalseAlarms + sum(noise_detections(:));

end

%%\ Calculate Measured Pfa

totalTestedCells = numMaps * testedCellsPerMap;
measured_Pfa = totalFalseAlarms / totalTestedCells;

fprintf('\n CFAR VALIDATION \n');
fprintf('Noise maps = %d\n',numMaps);
fprintf('Total false alarms = %d\n',totalFalseAlarms);
fprintf('Total tested cells = %d\n',totalTestedCells);
fprintf('Measured Pfa = %.6g\n',measured_Pfa);
fprintf('Design Pfa = %.6g\n',1e-4);
fprintf('Pfa ratio = %.4f\n',measured_Pfa/1e-4);

end


%[appendix]{"version":"1.0"}
%---
