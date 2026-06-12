%%%%%%%%%%%%%%%%%%%%%%%
% Generate Figures 1,2,3
%%%%%%%%%%%%%%%%%%%%%%%
clear; clc; 
%close all;
rng(1);
params_truth = struct();
params_truth.T      = 30;
params_truth.dt     = 1.0;
params_truth.ell_t  = 6.0;   % OU correlation length for alpha
params_truth.sigma_t= 1.0;   % OU marginal std dev for alpha

% Grid + time settings for history
params_grid.Nx = 80;
params_grid.Ny = 80;
params_hist.T  = 500;    % history length
params_hist.dt = 1.0;

params_obs = struct();
params_obs.N        = 5;      % number of vessels
params_obs.dt       = params_truth.dt;
params_obs.report_p = 0.6;    % reporting probability per step
params_obs.speed    = 0.8;    % vessel nominal through-water speed for motion (trajectory only)
params_obs.turn_std = 0.12;   % heading random walk
params_obs.stayoutside = 'reflect';

% STW OU params
params_obs.ell_v    = 15;
params_obs.sigma_v  = 0.25;

% Measurement noise
params_obs.sigma_y  = 0.1;   % per component std dev

params_flow = struct();
params_flow.ell_t   = params_truth.ell_t;
params_flow.sigma_t = params_truth.sigma_t;

params_OU.ell = params_truth.ell_t; 
params_OU.sig = params_truth.sigma_t;
% Choose KL rank to estimate and also use for truth generation
r = 20;
[Uhist, Vhist] = make_synthetic_history(params_OU,params_grid, params_hist, r);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
opts = struct('use_svds', true, 'demean', true);
basis = estimate_kl_basis(Uhist, Vhist, r, opts);

% Helpful: store r for build_measurement convenience
basis.r = r;
%% ---------------------------
%  B) Generate matched-model truth from estimated KL basis
%  ---------------------------
params_truth = struct();
params_truth.T      = 30;
params_truth.dt     = 1.0;
params_truth.ell_t  = params_OU.ell;   % OU correlation length for alpha
params_truth.sigma_t= 1.0;   % OU marginal std dev for alpha
[Utrue, Vtrue, alpha_true] = sample_uv_truth_from_kl(basis, params_truth);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
obs = simulate_vessel_observations(Utrue, Vtrue, params_obs);
display('Running figure 1')
fig1_synthetic_setup(Utrue, Vtrue, obs, 10)
%%%%%%%%%%%%%%%%
display('Running figure 2')
exp_baseline(Utrue,Vtrue,basis,params_flow,params_obs);
%%%%%%%%%%%%%%%%
N_list     = [1 5 10 20 30 40 70 100];
sigma_list = [0.05 0.1 0.2 0.5];   % per-component std
MC = 10;                               % error bars (set 1 for fast)
%%%%%%%%%%%%%%%%
display('Running figure 3')
out = exp_mse_vs_N_multi_noise(Utrue,Vtrue,basis,params_flow,params_obs, ...
                               N_list, sigma_list, MC);
%%%%%%%%%%%%%%%%
display('Running figure 4')
exp_design_surface(Utrue,Vtrue,basis,params_flow,params_obs);

