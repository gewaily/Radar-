function detections = cfar_ca_1d (signal, numTraining, numGuard, alpha)

power_signal = signal;  

N = length(power_signal);
detections = false(N, 1); %initially we assume no cells contain detected targets

firstCell = numTraining + numGuard + 1;
lastCell = N - numTraining - numGuard;

for i = firstCell:lastCell
    leftTraining = power_signal(i-numGuard-numTraining : i-numGuard-1);

    rightTraining = power_signal(i+numGuard+1 : i+numGuard+numTraining); %two expressions select the four training cells on each side, skipping the guard cells
trainingCells = [leftTraining, rightTraining]; %combining into 1 array so we can calc their noise pow

noiseLevel = mean(trainingCells);

threshold = alpha * noiseLevel;

if power_signal(i) > threshold
    detections(i) = true;
end

end

end 




















%[appendix]{"version":"1.0"}
%---
