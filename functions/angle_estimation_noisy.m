function [dets, unique_row, unique_col, unique_targets] = angle_estimation_noisy(row1, col1, row2, col2, row3, col3, row4, col4, cube_noisy, r, speed, quiet)
Nangle = 64;
P = sum(abs(cube_noisy), 3);
if ~quiet
    P_dB = 20*log10(P/max(P(:)));
end
sz = [256 128];
mutual = intersect(intersect(sub2ind(sz,row1,col1), sub2ind(sz,row2,col2)), ...
    intersect(sub2ind(sz,row3,col3), sub2ind(sz,row4,col4)));
[row, col] = ind2sub(sz, mutual);

P4 = mean(abs(cube_noisy).^2, 3);
pw = P4(sub2ind(size(P4), row, col));
[~, order] = sort(pw, 'descend');     
rb = row(order);
db = col(order);
gate = 3;

%% Angle of every detection
angle_axis = asind(2*(-Nangle/2:Nangle/2-1).'/Nangle);   % column, same sign convention as gen_cube
if isempty(rb)
    if ~quiet
        warning('no detections, try a smaller margin_dB');
    end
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

    if ~quiet
        spec_dB = 20*log10(abs(spec) + eps);
    end
end
range_th = 1;
velocity_th = 1;
unique_targets = zeros(0, 3);
unique_idx = []; % Tracks original row indices for spec_dB
unique_col = [];
unique_row = [];
for i = 1:size(dets, 1)
    duplicate = false;
    if ~isempty(unique_targets)
        range_diff = abs(unique_targets(:,1) - dets(i,1));
        velocity_diff = abs(unique_targets(:,2) - dets(i,2));
        if any((range_diff < range_th) & (velocity_diff < velocity_th))
            duplicate = true;
        end
    end
    if ~duplicate
        unique_targets = [unique_targets; dets(i,:)];
        unique_idx = [unique_idx; i];
        [xr,~] = find(r==dets(i,1));
        if xr~=0 
            unique_row = [unique_row, xr];
        end

        [xr,~] = find(speed.'==dets(i,2));
        if xr~=0 
            unique_col = [unique_col, xr];
        end
    end
end

if ~quiet
    figure;
    hold on;
    for i = 1:size(unique_targets, 1)
        plot(angle_axis, spec_dB(unique_idx(i), :), 'LineWidth', 1.5);
    end
    xlabel('Angle (degrees)');
    ylabel('Magnitude (dB)');
    title('Angle Estimation');
end
end
