function dets = angle_estimation_noisy(rb , db,cube_noisy,targets,r,speed)
Nangle=64;
P = sum(abs(cube_noisy), 3);
P_dB = 20*log10(P/max(P(:)));
[~, order] = sort(rb);
rb = rb(order);
db = db(order);
p = radar_params();
gate=3;

%% Angle of every detection
angle_axis = asind(2*(-Nangle/2:Nangle/2-1).'/Nangle);   % column, same sign convention as gen_cube
if isempty(rb)
    warning('no detections, try a smaller margin_dB');
    dets = zeros(0,4);
    spec_dB = zeros(0, Nangle);
else
    idx  = sub2ind(size(P), rb, db);
    rd2  = reshape(cube_noisy, [], size(cube_noisy,3));      % (Ns*Nc) x 4
    V    = rd2(idx, :);                      % one row per detection: its four antenna values
    spec = fftshift(fft(V, Nangle, 2), 2);   % angle spectrum of each detection
    [~, ia] = max(abs(spec), [], 2);
    angles  = angle_axis(ia);
    angles  = angles(:);
    dets    = [r(rb), speed(db).' , angles];

    spec_dB = 20*log10(abs(spec) ./ max(abs(spec), [], 2) + eps);
end

range_thresh = 0.5; % meters
vel_thresh   = 0.5; % m/s

unique_dets = []; % Stores the filtered [Range, Velocity, Angle]

for i = 1:size(dets, 1)
    r = dets(i, 1);
    v = dets(i, 2);
    a = dets(i, 3);

    is_duplicate = false;

    
    if ~isempty(unique_dets)
        range_diff = abs(unique_dets(:, 1) - r);
        vel_diff   = abs(unique_dets(:, 2) - v);

        if any(range_diff < range_thresh & vel_diff < vel_thresh)
            is_duplicate = true;
        end
    end

    if ~is_duplicate
        unique_dets = [unique_dets; r, v, a];
        fprintf('Target %d: Range = %.1f m, Velocity = %.1f m/s, Estimated Angle = %.1f deg\n', ...
            size(unique_dets, 1), r, v, a);
    end
end
%% Match each true target to a detection, plot its angle spectrum, print true vs estimated
Rmax  = p.fs*p.c/(2*p.S);                    % range wraps at Rmax
v_per = p.lambda/(2*p.Tc);                     % speed wraps every v_per
dR = r(2) - r(1);
dv = speed(2) - speed(1);

figure;
hold on;
grid on;
names = {};
for t = 1:size(targets,1)
    % where this target appears after range and Doppler wrap-around
    R_alias = mod(targets(t,1), Rmax);
    v_alias = targets(t,2) - round(targets(t,2)/v_per)*v_per;
    % nearest detection, distance measured in bins
    d = hypot((dets(:,1) - R_alias)/dR, (dets(:,2) - v_alias)/dv);
    [dmin, j] = min(d);
    if ~isempty(dmin) && dmin <= gate
        plot(angle_axis, spec_dB(j,:), 'LineWidth', 1.5);
        names{end+1} = sprintf('Target %d', t);
        fprintf('Target %d: True Angle = %.1f deg, Estimated Angle = %.1f deg\n', ...
            t, targets(t,3), dets(j,3));
    else
        fprintf('Target %d: True Angle = %.1f deg, not detected\n', t, targets(t,3));
    end
end
xlabel('Angle (degrees)');
ylabel('Magnitude (dB)');
title('Angle Estimation');
if ~isempty(names)
    legend(names);
end
xlim([-90 90]);
ylim([-40 5]);
end
xlim([-90 90]);
ylim([-40 5]);
end
