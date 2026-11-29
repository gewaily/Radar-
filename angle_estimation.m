%function takes the range_doppler cube and the target list, takes the FFT across
%the antennas at each target's range-Doppler cell, plots the angle spectra and
%prints true vs estimated angle
function angle_estimation(X_doppler, range_axis, velocity_axis, targets)

p = radar_params();

lambda = p.c / p.fc;

R = targets(:,1);
v = targets(:,2);
theta = targets(:,3);

Nt = length(R);

%Angle FFT

Nangle = 64;

% Spatial frequency axis
spatial_freq = (-Nangle/2:Nangle/2-1)/Nangle;

% Convert spatial frequency to angle
angle_axis = asind(2*spatial_freq);

%Estimate the angle of each target

figure;
hold on;
grid on;

for t = 1:Nt

    % Find the target's expected velocity after Doppler aliasing
    velocity_period = lambda/(2*p.Tc);

    v_alias = v(t) - ...
        round(v(t)/velocity_period)*velocity_period;

    % Find the nearest Range bin
    [~,rbin] = min(abs(range_axis - R(t)));

    % Find the nearest Doppler bin
    [~,dbin] = min(abs(velocity_axis - v_alias));

    % Extract the signal from all four antennas
    antenna_data = squeeze( ...
        X_doppler(rbin,dbin,:) );

    % FFT across antennas, zero-padded to 64 points
    angle_fft = fftshift(fft(antenna_data,Nangle));

    % Normalize magnitude
    angle_dB = 20*log10( ...
        abs(angle_fft)/max(abs(angle_fft)) + eps);

    % Find the maximum peak
    [~,peak_index] = max(abs(angle_fft));

    % Estimated angle
    estimated_angle = angle_axis(peak_index);

    % Plot angle spectrum
    plot(angle_axis,angle_dB,'LineWidth',1.5);

    fprintf('Target %d: True Angle = %.1f deg, Estimated Angle = %.1f deg\n', ...
        t,theta(t),estimated_angle);

end

xlabel('Angle (degrees)');
ylabel('Magnitude (dB)');
title('Angle Estimation');

legend(arrayfun(@(t) sprintf('Target %d',t), 1:Nt, 'UniformOutput', false));

xlim([-90 90]);
ylim([-40 5]);
end
