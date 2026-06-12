function out = exp_mse_vs_N_multi_noise(Utrue,Vtrue,basis,params_flow,params_obs, N_list, sigma_list, MC)
%EXP_MSE_VS_N_MULTI_NOISE  Influence of additive observation noise.
%
% Plots MSE vs N for several sigma_y values, using a nested design in N:
%   - One shared "bank" of vessel trajectories + headings + STW (size Nmax)
%   - For each N: take first N vessels from bank
%   - For each sigma_y: add fresh Gaussian noise to the same noiseless measurements
%
% Inputs:
%   Utrue,Vtrue   : Ny x Nx x T truth
%   basis         : KL basis struct
%   params_flow   : flow/KF parameters
%   params_obs    : observation parameters (except sigma_y overridden here)
%   N_list        : vector of fleet sizes
%   sigma_list    : vector of sigma_y values (per-component std)
%   MC            : number of Monte Carlo repeats for noise averaging (default 1)
%
% Output:
%   out struct with fields mse_mean (|sigma| x |N|) and mse_std_mc

if nargin < 8 || isempty(MC), MC = 1; end

Nmax = max(N_list);

% 1) Simulate a single bank (trajectories + headings + STW), and noiseless y0
params_obs0 = params_obs;
params_obs0.sigma_y = 0.0; % important: bank will store noiseless measurements

bank = simulate_vessels_fullbank(Utrue, Vtrue, params_obs0, Nmax);

mse_mean = zeros(numel(sigma_list), numel(N_list));
mse_std  = zeros(numel(sigma_list), numel(N_list));

for is = 1:numel(sigma_list)
    sig = sigma_list(is);

    mse_mc = zeros(MC, numel(N_list));

    for mci = 1:MC
        % For reproducibility across conditions (optional)
        % rng(1000 + 10*is + mci);

        for j = 1:numel(N_list)
            N = N_list(j);

            % 2) Build obs for first N vessels, adding noise with std sig
            obs = build_obs_from_bank_with_noise(bank, N, sig);

            % 3) Run KF+RTS
            filt   = run_augmented_kf(obs, basis, params_flow, params_obs);
            smooth = run_rts_smoother(filt);

            % 4) Grid MSE averaged over time
            [~, mse_bar] = mse_time_series(Utrue, Vtrue, basis, smooth);
            mse_mc(mci,j) = mse_bar;
        end
    end

    mse_mean(is,:) = mean(mse_mc, 1);
    mse_std(is,:)  = std(mse_mc, 0, 1);
end

% ---- Plot
figure('Units','inches','Position',[1 1 12 6]);
tiledlayout(1,1,'TileSpacing','compact','Padding','compact');
nexttile;
hold on;
for is = numel(sigma_list):-1:1
    % mean curve
    plot(N_list, mse_mean(is,:), 'o-','LineWidth',1.5, ...
        'DisplayName', sprintf('\\sigma_y = %.3g', sigma_list(is)));

    % optional: error bars from MC
    if MC > 1
        errorbar(N_list, mse_mean(is,:), mse_std(is,:), 'LineStyle','none', ...
            'HandleVisibility','off');
    end
end
grid on; 
xlabel('Number of vessels N'); ylabel('Mean grid MSE');
title('Impact of additive observation noise: MSE vs N');
legend('Location','SouthWest'); hold off;
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 20);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',20,'FontWeight', 'bold')
%print(gcf, 'Fig_3.png', '-dpng', '-r600');

out = struct();
out.N_list = N_list(:);
out.sigma_list = sigma_list(:);
out.mse_mean = mse_mean;
out.mse_std_mc = mse_std;
out.MC = MC;
end
