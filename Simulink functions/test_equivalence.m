%% test_equivalence.m
% Milestone 2 (T2): Back-to-back equivalence test comparing:
%   - Frozen Milestone 1 MATLAB functions (m1_ref/)
%   - Codegen-ready MATLAB functions (simulink_funcs/)
%   - Compiled Simulink models (models/*.slx)
%
% Pass criteria (from Milestone 2 Guide):
%   - Radar cube max relative error < 1e-9
%   - RD map & X_doppler max relative error < 1e-9
%   - Angle estimation / detection list exact match on range, speed, angle

clc;
rootDir = fileparts(mfilename('fullpath'));
addpath(rootDir);
addpath(fullfile(rootDir, 'params'));
addpath(fullfile(rootDir, 'm1_ref'));
addpath(fullfile(rootDir, 'simulink_funcs'));
addpath(fullfile(rootDir, 'models'));

clear p;
p_ref = radar_params(1);
Pt = 0.1; Gt = 10; Gr = 10;
C  = Pt * Gt * Gr * (p_ref.lambda^2) / ((4 * pi)^3);

% Nominal 3-target test scenario: [range(m), speed(m/s), angle(deg)]
T_m1     = [40, 10, 0; 65, -12, 20; 90, 5, -35];
sigma_m1 = [10; 10; 10];

% Fixed-size padded inputs (MAX_TARGETS = 10)
T_sl          = zeros(10, 3);
T_sl(1:3, :)  = T_m1;
sigma_sl      = zeros(10, 1);
sigma_sl(1:3) = sigma_m1;
num_targets   = 3;

tol = 1e-9;
all_pass = true;

fprintf('============================================================\n');
fprintf('  Milestone 2 (T2) Equivalence Verification Report\n');
fprintf('============================================================\n');

%% 1. Frozen M1 Reference Run
[cube_m1, ~, ~, ~, ~] = gen_rd_data(T_m1, sigma_m1, p_ref, C);
[RD1_m1, RD_dB_m1, r_m1, v_m1, X_dop_m1] = range_doppler(cube_m1, p_ref);

% Create synthetic CFAR masks (same peak cells across all 4 antennas)
cfar_masks = false(256, 128, 4);
for a = 1:4
    mag = abs(X_dop_m1(:, :, a));
    cfar_masks(:, :, a) = (mag > 0.05 * max(mag(:)));
end
[row1, col1] = find(cfar_masks(:, :, 1));
[row2, col2] = find(cfar_masks(:, :, 2));
[row3, col3] = find(cfar_masks(:, :, 3));
[row4, col4] = find(cfar_masks(:, :, 4));

[~, urow_m1, ucol_m1, utarg_m1] = angle_estimation_noisy( ...
    row1, col1, row2, col2, row3, col3, row4, col4, X_dop_m1, r_m1, v_m1, true);

%% 2. Simulink Block 1: blk_gen_rd_data.slx vs M1
simIn1 = Simulink.SimulationInput('blk_gen_rd_data');
simIn1 = simIn1.setExternalInput(make_ds({T_sl, sigma_sl, num_targets, C}));
out1   = sim(simIn1);
cube_sl = extract_first_sample(out1.yout.getElement(1).Values.Data);

err_cube = max(abs(cube_sl(:) - cube_m1(:))) / max(abs(cube_m1(:)));
pass1 = err_cube < tol;
all_pass = all_pass && pass1;
fprintf('[%s] blk_gen_rd_data.slx       | max rel err = %.3e (tol < 1e-9)\n', tf_str(pass1), err_cube);

%% 3. Simulink Block 2: blk_range_doppler.slx vs M1
simIn2 = Simulink.SimulationInput('blk_range_doppler');
simIn2 = simIn2.setExternalInput(make_ds({cube_sl}));
out2   = sim(simIn2);

RD_cube_sl = extract_first_sample(out2.yout.getElement(1).Values.Data);
RD_dB_sl   = extract_first_sample(out2.yout.getElement(2).Values.Data);
r_sl       = extract_first_sample(out2.yout.getElement(3).Values.Data);
v_sl       = extract_first_sample(out2.yout.getElement(4).Values.Data);
X_dop_sl   = extract_first_sample(out2.yout.getElement(5).Values.Data);

err_rd   = max(abs(RD_cube_sl(:,:,1) - RD1_m1), [], 'all') / max(abs(RD1_m1(:)));
err_xdop = max(abs(X_dop_sl(:) - X_dop_m1(:))) / max(abs(X_dop_m1(:)));
err_r    = max(abs(r_sl(:) - r_m1(:)));
err_v    = max(abs(v_sl(:) - v_m1(:)));
pass2 = (err_rd < tol) && (err_xdop < tol) && (err_r < tol) && (err_v < tol);
all_pass = all_pass && pass2;
fprintf('[%s] blk_range_doppler.slx     | RD err = %.3e, X_dop err = %.3e\n', tf_str(pass2), err_rd, err_xdop);

%% 4. Simulink Block 3: blk_angle_estimation.slx vs M1
simIn3 = Simulink.SimulationInput('blk_angle_estimation');
simIn3 = simIn3.setExternalInput(make_ds({cfar_masks, X_dop_sl, r_sl, v_sl}));
out3   = sim(simIn3);

det_table_sl = extract_first_sample(out3.yout.getElement(1).Values.Data);
num_dets_sl  = extract_first_sample(out3.yout.getElement(4).Values.Data);

utarg_sl = det_table_sl(1:num_dets_sl, 1:3);
pass3 = isequal(size(utarg_sl), size(utarg_m1)) && ...
        (max(abs(utarg_sl(:) - utarg_m1(:))) < tol);
all_pass = all_pass && pass3;
fprintf('[%s] blk_angle_estimation.slx  | num_dets = %d (M1 = %d), max diff = %.3e\n', ...
    tf_str(pass3), num_dets_sl, size(utarg_m1, 1), max(abs(utarg_sl(:) - utarg_m1(:))));

%% 5. End-to-End Chain Model: my_radar_chain_test.slx
out4 = sim('my_radar_chain_test');
det_chain = extract_first_sample(out4.yout.getElement(1).Values.Data);
n_chain   = extract_first_sample(out4.yout.getElement(2).Values.Data);
pass4 = (n_chain == size(utarg_m1, 1)) && ...
        (max(abs(det_chain(1:n_chain, 1:3) - utarg_m1), [], 'all') < tol);
all_pass = all_pass && pass4;
fprintf('[%s] my_radar_chain_test.slx   | end-to-end detections = %d\n', tf_str(pass4), n_chain);

fprintf('------------------------------------------------------------\n');
fprintf('Detected Targets [Range(m), Speed(m/s), Angle(deg)]:\n');
for i = 1:n_chain
    fprintf('  Target %d: R = %6.2f m | v = %+6.2f m/s | theta = %+6.2f deg\n', ...
        i, det_chain(i,1), det_chain(i,2), det_chain(i,3));
end
fprintf('============================================================\n');
if all_pass
    fprintf('OVERALL RESULT: PASS (All Simulink blocks match M1 < 1e-9)\n');
else
    error('OVERALL RESULT: FAIL — inspect differences above.');
end

%% Helper functions
function ds = make_ds(vals)
    ds = Simulink.SimulationData.Dataset;
    for k = 1:numel(vals)
        ts = timeseries(vals{k}, 0);
        ds = ds.addElement(ts);
    end
end

function val = extract_first_sample(data)
    % Simulink Dataset logs N-D signals with time on the last or first dim
    % For StopTime=0 (1 sample), trailing/leading singleton time dim may appear
    sz = size(data);
    if numel(sz) >= 2 && sz(end) == 1
        val = squeeze_last(data);
    else
        val = data;
    end
end

function out = squeeze_last(A)
    sz = size(A);
    if numel(sz) > 2 && sz(end) == 1
        out = reshape(A, sz(1:end-1));
    else
        out = A;
    end
end

function s = tf_str(flag)
    if flag
        s = 'PASS';
    else
        s = 'FAIL';
    end
end
