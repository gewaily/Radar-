function det_targets = main_func(T, SNR_inp, enable_noise, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference, quiet)

TF = 6/5;
p1 = radar_params(1);
p2 = radar_params(TF);
sigma = [10];
Pt = .1;
Gt = 10;
Gr = 10;
C = Pt*Gt*Gr*((p1.lambda)^2)/ (((4*pi)^3));

unique_targets1 = Frame(T, sigma, p1, Pt, Gt, Gr, SNR_inp, enable_noise, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference, quiet);
unique_targets2 = Frame(T, sigma, p2, Pt, Gt, Gr, SNR_inp, enable_noise, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference, quiet);

x1 = zeros(size(unique_targets1,1),1);
y1 = zeros(size(unique_targets1,1),1);
Vmax1 = p1.vmax;

for i = 1:size(unique_targets1, 1)
    sigam_det = (unique_targets1(i,4)* (unique_targets1(i,1).^4))/(C);
    if ~quiet
        fprintf('Target %d: Range = %.1f m, Velocity = %.1f m/s, Estimated Angle = %.1f deg,Power=%.3e Sigma=%.1f\n', ...
            i, unique_targets1(i,1), unique_targets1(i,2), unique_targets1(i,3), unique_targets1(i,4), sigam_det);
    end
    [x1(i), y1(i)] = pol2cart(deg2rad(unique_targets1(i,3)), unique_targets1(i,1));
end

x2 = zeros(size(unique_targets2,1),1);
y2 = zeros(size(unique_targets2,1),1);
V2 = zeros(size(unique_targets2,1),1);
V  = zeros(size(unique_targets2,1),1);
Vmax2 = p2.vmax;
range_pair_tol = 2 * p1.res;

det_targets = zeros(size(unique_targets2,1), 5);

for i = 1:size(unique_targets2, 1)
    sigam_det = (unique_targets2(i,4)* (unique_targets2(i,1).^4))/(C);
    V2(i) = unique_targets2(i,2);
    V(i)  = V2(i);

    % Pair Frame 2 detection with nearest Frame 1 detection in range
    if ~isempty(unique_targets1)
        [min_r_diff, idx1] = min(abs(unique_targets1(:,1) - unique_targets2(i,1)));
        if min_r_diff <= range_pair_tol
            v1_match = unique_targets1(idx1, 2);
            best_err = 1.0;
            for j = -2:2
                for K = -3:3
                    v2_unwrapped = V2(i) + 2*K*Vmax2;
                    err = abs((v1_match + 2*j*Vmax1) - v2_unwrapped);
                    if err < best_err
                        best_err = err;
                        V(i) = v2_unwrapped;
                    end
                end
            end
        end
    end

    if ~quiet
        fprintf('Target %d: Range = %.1f m, Velocity = %.1f m/s, Estimated Angle = %.1f deg,Power=%.3e Sigma=%.1f\n', ...
            i, unique_targets2(i,1), V(i), unique_targets2(i,3), unique_targets2(i,4), sigam_det);
    end
    [x2(i), y2(i)] = pol2cart(deg2rad(unique_targets2(i,3)), unique_targets2(i,1));
    det_targets(i, :) = [unique_targets2(i,1), V(i), unique_targets2(i,3), unique_targets2(i,4), sigam_det];
end

if ~quiet
    figure();
    scatter(x1, y1);
    hold on
    scatter(x2, y2);
    axis([-100 100 -100 100])
end
end