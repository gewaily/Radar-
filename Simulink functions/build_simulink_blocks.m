%% build_simulink_blocks.m
% Milestone 2 (T0 + T1): Creates the Simulink Data Dictionary (.sldd),
% builds 3 standalone MATLAB-Function Simulink block models:
%   1) models/blk_gen_rd_data.slx
%   2) models/blk_range_doppler.slx
%   3) models/blk_angle_estimation.slx
% and 1 integrated chain test model:
%   4) models/my_radar_chain_test.slx
%
% Fixed-step discrete solver, step size = 6.4 ms (1 radar frame per step).

clc;
rootDir = fileparts(mfilename('fullpath'));
addpath(rootDir);
addpath(fullfile(rootDir, 'params'));
addpath(fullfile(rootDir, 'simulink_funcs'));

modelsDir = fullfile(rootDir, 'models');
if ~exist(modelsDir, 'dir')
    mkdir(modelsDir);
end

%% 1. Create Simulink Data Dictionary (radar_data.sldd)
slddPath = fullfile(rootDir, 'radar_data.sldd');
Simulink.data.dictionary.closeAll('-discard');
if exist(slddPath, 'file')
    delete(slddPath);
end

dd = Simulink.data.dictionary.create(slddPath);
dDataSect = getSection(dd, 'Design Data');

p_struct = radar_params(1);
busInfo  = Simulink.Bus.createObject(p_struct);
RadarParamsBus = evalin('base', busInfo.busName);
evalin('base', sprintf('clear %s', busInfo.busName));

p_param = Simulink.Parameter(p_struct);
p_param.DataType = 'Bus: RadarParamsBus';

addEntry(dDataSect, 'RadarParamsBus', RadarParamsBus);
addEntry(dDataSect, 'p', p_param);
addEntry(dDataSect, 'FRAME_TIME', 0.0064);
addEntry(dDataSect, 'MAX_TARGETS', 10);
addEntry(dDataSect, 'MAX_DETS', 32);

saveChanges(dd);
close(dd);
fprintf('[OK] Created Data Dictionary: %s\n', slddPath);

%% 2. Build Standalone Model 1: blk_gen_rd_data.slx
mdl1 = 'blk_gen_rd_data';
init_model(mdl1, slddPath);

add_block('simulink/Sources/In1',  [mdl1 '/targets'],     'Position', [30  40  60  54]);
add_block('simulink/Sources/In1',  [mdl1 '/sigma'],       'Position', [30  90  60 104]);
add_block('simulink/Sources/In1',  [mdl1 '/num_targets'], 'Position', [30 140  60 154]);
add_block('simulink/Sources/In1',  [mdl1 '/C'],           'Position', [30 190  60 204]);

set_param([mdl1 '/targets'],     'PortDimensions', '[10 3]', 'OutDataTypeStr', 'double');
set_param([mdl1 '/sigma'],       'PortDimensions', '[10 1]', 'OutDataTypeStr', 'double');
set_param([mdl1 '/num_targets'], 'PortDimensions', '1',      'OutDataTypeStr', 'double');
set_param([mdl1 '/C'],           'PortDimensions', '1',      'OutDataTypeStr', 'double');

add_block('simulink/User-Defined Functions/MATLAB Function', [mdl1 '/Gen_RD_Data'], ...
    'Position', [170 40 360 205]);
add_block('simulink/Sinks/Out1', [mdl1 '/radar_cube'], 'Position', [450 115 480 129]);

set_mlfunc_script(mdl1, 'Gen_RD_Data', strjoin({
    'function x = Gen_RD_Data(targets, sigma, num_targets, C, p)'
    '%#codegen'
    'x = gen_rd_data_sl(targets, sigma, num_targets, C, p);'
    'end'
}, newline), {'p'});

add_line(mdl1, 'targets/1',     'Gen_RD_Data/1');
add_line(mdl1, 'sigma/1',       'Gen_RD_Data/2');
add_line(mdl1, 'num_targets/1', 'Gen_RD_Data/3');
add_line(mdl1, 'C/1',           'Gen_RD_Data/4');
add_line(mdl1, 'Gen_RD_Data/1', 'radar_cube/1');

save_system(mdl1, fullfile(modelsDir, [mdl1 '.slx']));
close_system(mdl1);
fprintf('[OK] Built %s.slx\n', mdl1);

%% 3. Build Standalone Model 2: blk_range_doppler.slx
mdl2 = 'blk_range_doppler';
init_model(mdl2, slddPath);

add_block('simulink/Sources/In1', [mdl2 '/radar_cube'], 'Position', [30 110 60 124]);
set_param([mdl2 '/radar_cube'], 'PortDimensions', '[256 128 4]', ...
    'OutDataTypeStr', 'double', 'SignalType', 'complex');

add_block('simulink/User-Defined Functions/MATLAB Function', [mdl2 '/Range_Doppler'], ...
    'Position', [170 30 370 210]);

add_block('simulink/Sinks/Out1', [mdl2 '/RD_cube'],       'Position', [470  40 500  54]);
add_block('simulink/Sinks/Out1', [mdl2 '/RD_dB'],         'Position', [470  75 500  89]);
add_block('simulink/Sinks/Out1', [mdl2 '/range_axis'],    'Position', [470 110 500 124]);
add_block('simulink/Sinks/Out1', [mdl2 '/velocity_axis'], 'Position', [470 145 500 159]);
add_block('simulink/Sinks/Out1', [mdl2 '/X_doppler'],     'Position', [470 180 500 194]);

set_mlfunc_script(mdl2, 'Range_Doppler', strjoin({
    'function [RD_cube, RD_dB, range_axis, velocity_axis, X_doppler] = Range_Doppler(x, p)'
    '%#codegen'
    '[RD_cube, RD_dB, range_axis, velocity_axis, X_doppler] = range_doppler_sl(x, p);'
    'end'
}, newline), {'p'});

add_line(mdl2, 'radar_cube/1',    'Range_Doppler/1');
add_line(mdl2, 'Range_Doppler/1', 'RD_cube/1');
add_line(mdl2, 'Range_Doppler/2', 'RD_dB/1');
add_line(mdl2, 'Range_Doppler/3', 'range_axis/1');
add_line(mdl2, 'Range_Doppler/4', 'velocity_axis/1');
add_line(mdl2, 'Range_Doppler/5', 'X_doppler/1');

save_system(mdl2, fullfile(modelsDir, [mdl2 '.slx']));
close_system(mdl2);
fprintf('[OK] Built %s.slx\n', mdl2);

%% 4. Build Standalone Model 3: blk_angle_estimation.slx
mdl3 = 'blk_angle_estimation';
init_model(mdl3, slddPath);

add_block('simulink/Sources/In1', [mdl3 '/cfar_masks'], 'Position', [30  40 60  54]);
add_block('simulink/Sources/In1', [mdl3 '/cube_noisy'], 'Position', [30  90 60 104]);
add_block('simulink/Sources/In1', [mdl3 '/r'],          'Position', [30 140 60 154]);
add_block('simulink/Sources/In1', [mdl3 '/speed'],      'Position', [30 190 60 204]);

set_param([mdl3 '/cfar_masks'], 'PortDimensions', '[256 128 4]', 'OutDataTypeStr', 'boolean');
set_param([mdl3 '/cube_noisy'], 'PortDimensions', '[256 128 4]', 'OutDataTypeStr', 'double', 'SignalType', 'complex');
set_param([mdl3 '/r'],          'PortDimensions', '[256 1]',     'OutDataTypeStr', 'double');
set_param([mdl3 '/speed'],      'PortDimensions', '[1 128]',     'OutDataTypeStr', 'double');

add_block('simulink/User-Defined Functions/MATLAB Function', [mdl3 '/Angle_Estimation'], ...
    'Position', [170 40 380 205]);

add_block('simulink/Sinks/Out1', [mdl3 '/det_table'], 'Position', [480  50 510  64]);
add_block('simulink/Sinks/Out1', [mdl3 '/det_rows'],  'Position', [480  95 510 109]);
add_block('simulink/Sinks/Out1', [mdl3 '/det_cols'],  'Position', [480 140 510 154]);
add_block('simulink/Sinks/Out1', [mdl3 '/num_dets'],  'Position', [480 185 510 199]);

set_mlfunc_script(mdl3, 'Angle_Estimation', strjoin({
    'function [det_table, det_rows, det_cols, num_dets] = Angle_Estimation(cfar_masks, cube_noisy, r, speed)'
    '%#codegen'
    '[det_table, det_rows, det_cols, num_dets] = angle_estimation_sl(cfar_masks, cube_noisy, r, speed);'
    'end'
}, newline), {});

add_line(mdl3, 'cfar_masks/1',       'Angle_Estimation/1');
add_line(mdl3, 'cube_noisy/1',       'Angle_Estimation/2');
add_line(mdl3, 'r/1',                'Angle_Estimation/3');
add_line(mdl3, 'speed/1',            'Angle_Estimation/4');
add_line(mdl3, 'Angle_Estimation/1', 'det_table/1');
add_line(mdl3, 'Angle_Estimation/2', 'det_rows/1');
add_line(mdl3, 'Angle_Estimation/3', 'det_cols/1');
add_line(mdl3, 'Angle_Estimation/4', 'num_dets/1');

save_system(mdl3, fullfile(modelsDir, [mdl3 '.slx']));
close_system(mdl3);
fprintf('[OK] Built %s.slx\n', mdl3);

%% 5. Build End-to-End Test Chain: my_radar_chain_test.slx
% Wires: Scenario Constants -> Gen_RD_Data -> Range_Doppler -> Mock_Peak_Mask -> Angle_Estimation
mdl4 = 'my_radar_chain_test';
init_model(mdl4, slddPath);

% Nominal 3-target scenario constants (padded to 10 targets)
T_init = zeros(10, 3);
T_init(1:3, :) = [40, 10, 0; 65, -12, 20; 90, 5, -35];
S_init = zeros(10, 1);
S_init(1:3) = [10; 10; 10];
C_val = 0.1 * 10 * 10 * (p_struct.lambda^2) / ((4 * pi)^3);

add_block('simulink/Sources/Constant', [mdl4 '/Targets'],     'Position', [20  40  90  60], 'Value', mat2str(T_init));
add_block('simulink/Sources/Constant', [mdl4 '/Sigma'],       'Position', [20  85  90 105], 'Value', mat2str(S_init));
add_block('simulink/Sources/Constant', [mdl4 '/Num_Targets'], 'Position', [20 130  90 150], 'Value', '3');
add_block('simulink/Sources/Constant', [mdl4 '/Radar_C'],     'Position', [20 175  90 195], 'Value', sprintf('%.15e', C_val));

add_block('simulink/User-Defined Functions/MATLAB Function', [mdl4 '/Gen_RD_Data'], ...
    'Position', [160 40 310 195]);
add_block('simulink/User-Defined Functions/MATLAB Function', [mdl4 '/Range_Doppler'], ...
    'Position', [370 40 530 195]);
add_block('simulink/User-Defined Functions/MATLAB Function', [mdl4 '/Mock_CFAR_Mask'], ...
    'Position', [590 20 730 85]);
add_block('simulink/User-Defined Functions/MATLAB Function', [mdl4 '/Angle_Estimation'], ...
    'Position', [790 40 960 195]);

add_block('simulink/Sinks/Out1', [mdl4 '/det_table'], 'Position', [1030  55 1060  69]);
add_block('simulink/Sinks/Out1', [mdl4 '/num_dets'],  'Position', [1030 165 1060 179]);
add_block('simulink/Sinks/Terminator', [mdl4 '/Term_RD_dB'], 'Position', [580 100 600 115]);
add_block('simulink/Sinks/Terminator', [mdl4 '/Term_rows'],  'Position', [1030 95 1050 110]);
add_block('simulink/Sinks/Terminator', [mdl4 '/Term_cols'],  'Position', [1030 130 1050 145]);

set_mlfunc_script(mdl4, 'Gen_RD_Data', strjoin({
    'function x = Gen_RD_Data(targets, sigma, num_targets, C, p)'
    '%#codegen'
    'x = gen_rd_data_sl(targets, sigma, num_targets, C, p);'
    'end'
}, newline), {'p'});

set_mlfunc_script(mdl4, 'Range_Doppler', strjoin({
    'function [RD_cube, RD_dB, range_axis, velocity_axis, X_doppler] = Range_Doppler(x, p)'
    '%#codegen'
    '[RD_cube, RD_dB, range_axis, velocity_axis, X_doppler] = range_doppler_sl(x, p);'
    'end'
}, newline), {'p'});

% Simple threshold mask placeholder until teammate plugs in cfar_ca_2d block
set_mlfunc_script(mdl4, 'Mock_CFAR_Mask', strjoin({
    'function cfar_masks = Mock_CFAR_Mask(RD_cube)'
    '%#codegen'
    '% Placeholder threshold detector (replace with teammate CFAR block)'
    'cfar_masks = false(256, 128, 4);'
    'for a = 1:4'
    '    m = RD_cube(:, :, a);'
    '    thr = 0.05 * max(m(:));'
    '    cfar_masks(:, :, a) = (m > thr);'
    'end'
    'end'
}, newline), {});

set_mlfunc_script(mdl4, 'Angle_Estimation', strjoin({
    'function [det_table, det_rows, det_cols, num_dets] = Angle_Estimation(cfar_masks, cube_noisy, r, speed)'
    '%#codegen'
    '[det_table, det_rows, det_cols, num_dets] = angle_estimation_sl(cfar_masks, cube_noisy, r, speed);'
    'end'
}, newline), {});

add_line(mdl4, 'Targets/1',          'Gen_RD_Data/1');
add_line(mdl4, 'Sigma/1',            'Gen_RD_Data/2');
add_line(mdl4, 'Num_Targets/1',      'Gen_RD_Data/3');
add_line(mdl4, 'Radar_C/1',          'Gen_RD_Data/4');
add_line(mdl4, 'Gen_RD_Data/1',      'Range_Doppler/1');
add_line(mdl4, 'Range_Doppler/1',    'Mock_CFAR_Mask/1');
add_line(mdl4, 'Range_Doppler/2',    'Term_RD_dB/1');
add_line(mdl4, 'Mock_CFAR_Mask/1',   'Angle_Estimation/1');
add_line(mdl4, 'Range_Doppler/5',    'Angle_Estimation/2');
add_line(mdl4, 'Range_Doppler/3',    'Angle_Estimation/3');
add_line(mdl4, 'Range_Doppler/4',    'Angle_Estimation/4');
add_line(mdl4, 'Angle_Estimation/1', 'det_table/1');
add_line(mdl4, 'Angle_Estimation/2', 'Term_rows/1');
add_line(mdl4, 'Angle_Estimation/3', 'Term_cols/1');
add_line(mdl4, 'Angle_Estimation/4', 'num_dets/1');

save_system(mdl4, fullfile(modelsDir, [mdl4 '.slx']));
close_system(mdl4);
fprintf('[OK] Built %s.slx\n', mdl4);
fprintf('\nAll models built successfully! Run test_equivalence next.\n');

%% Helper functions
function init_model(mdlName, slddPath)
    if bdIsLoaded(mdlName)
        close_system(mdlName, 0);
    end
    new_system(mdlName);
    set_param(mdlName, 'DataDictionary', 'radar_data.sldd');
    set_param(mdlName, 'SolverType', 'Fixed-step');
    set_param(mdlName, 'Solver', 'FixedStepDiscrete');
    set_param(mdlName, 'FixedStep', '0.0064');
    set_param(mdlName, 'StartTime', '0');
    set_param(mdlName, 'StopTime', '0'); % 1 frame by default
    set_param(mdlName, 'ReturnWorkspaceOutputs', 'on');
    set_param(mdlName, 'SaveOutput', 'on');
    set_param(mdlName, 'SaveFormat', 'Dataset');
end

function set_mlfunc_script(mdlName, blkName, scriptText, paramNames)
    rt = sfroot;
    ch = rt.find('-isa', 'Stateflow.EMChart', 'Path', [mdlName '/' blkName]);
    ch.Script = scriptText;
    for i = 1:numel(paramNames)
        d = ch.find('-isa', 'Stateflow.Data', 'Name', paramNames{i});
        if ~isempty(d)
            d.Scope = 'Parameter';
            d.Tunable = false;
        end
    end
end
