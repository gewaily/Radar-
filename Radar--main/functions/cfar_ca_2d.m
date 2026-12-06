function detections = cfar_ca_2d(RD_power, numTrainingRange, numGuardRange, numTrainingDoppler, numGuardDoppler, alpha)

[numRows, numCols] = size(RD_power);

detections = false(numRows, numCols);

totalRange = numTrainingRange + numGuardRange;
totalDoppler = numTrainingDoppler + numGuardDoppler;

firstRow = totalRange + 1;   %When we select a CUT, we need enough surrounding cells to build its CFAR window
lastRow = numRows - totalRange;

firstCol = totalDoppler + 1;
lastCol = numCols - totalDoppler; 

for r = firstRow:lastRow

    for c = firstCol:lastCol

        window = RD_power(r-totalRange:r+totalRange,c-totalDoppler:c+totalDoppler);    % making a window where we extract the outer rectangular window surrounding our current CUT

        trainingWindow = window;

        trainingWindow(numTrainingRange+1 : numTrainingRange+2*numGuardRange+1,numTrainingDoppler+1 : numTrainingDoppler+2*numGuardDoppler+1) = NaN; %% Exclude the central guard region, including the CUT, from noise estimation(NaN) is sth to be ignored 

        noiseLevel = mean (trainingWindow(:), "omitnan");   
        threshold = alpha * noiseLevel;

        if RD_power(r,c) > threshold
            detections(r,c) = true;
        end
    end 


end




%[appendix]{"version":"1.0"}
%---
