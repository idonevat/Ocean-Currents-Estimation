function exp_design_surface(Utrue,Vtrue,basis,params_flow,params_obs)
% Figure 9: heatmap of MSE(r,N) and target contours

r_list = [2 4 6 8 10 12 15 20];
r_list = r_list(r_list <= size(basis.Phi_u,2));

N_list = 2:4:40;
Nmax   = max(N_list);

bank = simulate_vessels_fullbank(Utrue,Vtrue,params_obs,Nmax);

MSE = nan(numel(r_list), numel(N_list));

for jN=1:numel(N_list)
    obsN = build_obs_from_bank(bank, N_list(jN));

    for jr=1:numel(r_list)
        basis_r = truncate_basis(basis, r_list(jr));
        filt   = run_augmented_kf(obsN, basis_r, params_flow, params_obs);
        smooth = run_rts_smoother(filt);
        [~, MSE(jr,jN)] = mse_time_series(Utrue,Vtrue,basis_r,smooth);
    end
end

figure('Units','inches','Position',[1 1 12 6]);
tiledlayout(1,1,'TileSpacing','compact','Padding','compact');

nexttile;
imagesc(N_list, r_list, MSE);
set(gca,'YDir','normal');
colorbar; xlabel('N'); ylabel('r');
%title('Design surface: mean MSE(r,N)');

% Optional target contours
hold on;
targets = quantile(MSE(:), [0.25 0.5 0.75]);
[C,h] = contour(N_list, r_list, MSE, targets, 'k','LineWidth',1.2);
clabel(C,h);
hold off;

hold off;
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 20);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',18,'FontWeight', 'bold')
%print(gcf, 'Fig_4.png', '-dpng', '-r600');
end
