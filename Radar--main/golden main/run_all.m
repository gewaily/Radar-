clear; clc; close all;

addpath('..\functions')
addpath('..\impairments')
addpath('..\params')

%% [range, speed, angle]
T = [50   35 30];          
%45 25 0];

SNR_inp             = -2;     % Input SNR [dB]
enable_noise        = 1;
enable_IQ_imbalance = 1;
enable_phase_noise  = 1;
enable_ADC          = 1;
enable_interference = 1;
quiet               = false;  % Plot Range-Doppler maps, angle spectra, scatter plot & print targets

det_targets = main_func(T, SNR_inp, ...
    enable_noise, enable_IQ_imbalance, enable_phase_noise, enable_ADC, enable_interference, quiet);