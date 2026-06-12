%% run_all.m
% Runs all reproducible simulations for the manuscript.

clear; clc;close all;

rootDir = fileparts(mfilename('fullpath'));

fprintf('Running Experiment 1: Reanalysis-based simulations...\n');
cd(fullfile(rootDir, 'Step_reanalysis'));
run_simulation;

fprintf('Running Experiment 2: Pseudo-AIS synthetic simulations...\n');
cd(fullfile(rootDir, 'Step_general'));
run_simulation;

fprintf('All simulations completed.\n');
