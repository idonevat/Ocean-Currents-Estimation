function exp_baseline(Utrue,Vtrue,basis,params_flow,params_obs)
% Figures 1–2:
%   Fig 1: Truth snapshots + trajectories + KL energy (optional)
%   Fig 2: Truth vs posterior mean vs error snapshot

T = size(Utrue,3);

% Use a moderate number of vessels for baseline
N_base = params_obs.N;
Nmax = max(N_base, 20);

bank = simulate_vessels_fullbank(Utrue,Vtrue,params_obs,Nmax);
obs  = build_obs_from_bank(bank, N_base);

% Run inference
filt   = run_augmented_kf(obs, basis, params_flow, params_obs);
smooth = run_rts_smoother(filt);

% % --- Figure 1A: show a few truth snapshots
 snap = unique(round([1, T/3, 2*T/3]));
% figure('Name','Fig1A: Truth snapshots');
% for i=1:numel(snap)
%     k = snap(i);
%     sp1 = subplot(2,numel(snap),i);
%     imagesc(sp1, Utrue(:,:,k)); axis(sp1,'image'); colorbar; set(sp1,'YDir','normal');
%     title(sp1, sprintf('True u, k=%d',k));
% 
%     sp2 = subplot(2,numel(snap),numel(snap)+i);
%     imagesc(sp2, Vtrue(:,:,k)); axis(sp2,'image'); colorbar; set(sp2,'YDir','normal');
%     title(sp2, sprintf('True v, k=%d',k));
% end

% --- Figure 1B: trajectories overlay
% figure('Name','Fig1B: Trajectories overlay');
% k0 = snap(1);
% speed0 = sqrt(Utrue(:,:,k0).^2 + Vtrue(:,:,k0).^2);
% imagesc(speed0); axis image; set(gca,'YDir','normal'); colorbar;
% title(sprintf('Trajectories over |u| at k=%d',k0)); hold on;
% 
% N = obs.N;
% for i=1:N
%     x = squeeze(obs.s(i,1,:));
%     y = squeeze(obs.s(i,2,:));
%     plot(x,y,'-','LineWidth',1.0);
%     % mark reporting times
%     rep = false(T,1);
%     for kk=1:T
%         if any(obs.active{kk}==i), rep(kk)=true; end
%     end
%     plot(x(rep),y(rep),'.','MarkerSize',10);
% end
% hold off;

% % --- Figure 2: truth vs estimate vs error for a snapshot
% k = snap(end);
% [Uhat,Vhat] = reconstruct_from_state(smooth.m_smooth{k}, basis);
% 
% err = sqrt((Utrue(:,:,k)-Uhat).^2 + (Vtrue(:,:,k)-Vhat).^2);
% 
% figure('Name','Fig2: Baseline reconstruction');
% subplot(2,3,1); imagesc(Utrue(:,:,k)); axis image; colorbar; set(gca,'YDir','normal');
% title(sprintf('True u (t=%d)',k));
% subplot(2,3,2); imagesc(Uhat); axis image; colorbar; set(gca,'YDir','normal');
% title('Posterior mean u');
% subplot(2,3,3); imagesc(Utrue(:,:,k)-Uhat); axis image; colorbar; set(gca,'YDir','normal');
% title('u error');
% 
% subplot(2,3,4); imagesc(Vtrue(:,:,k)); axis image; colorbar; set(gca,'YDir','normal');
% title(sprintf('True v (t=%d)',k));
% subplot(2,3,5); imagesc(Vhat); axis image; colorbar; set(gca,'YDir','normal');
% title('Posterior mean v');
% subplot(2,3,6); imagesc(err); axis image; colorbar; set(gca,'YDir','normal');
% title('Error magnitude');

k = snap(end);
[Uhat,Vhat] = reconstruct_from_state(smooth.m_smooth{k}, basis);
err = sqrt((Utrue(:,:,k)-Uhat).^2 + (Vtrue(:,:,k)-Vhat).^2);

figure('Units','inches','Position',[1 1 12 6]);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

nexttile;
%subplot(2,3,1); 

imagesc(Utrue(:,:,k)); axis image; colorbar; set(gca,'YDir','normal');
title(sprintf('True u'));
set(gca, 'XTick', []);
set(gca, 'YTick', []);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',16,'FontWeight', 'bold')

%subplot(2,3,2);
 nexttile; 
 imagesc(Uhat); axis image; colorbar; set(gca,'YDir','normal');
title('Posterior mean u');
set(gca, 'XTick', []);
set(gca, 'YTick', []);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',16,'FontWeight', 'bold')
%subplot(2,3,3);
nexttile; 
imagesc(Utrue(:,:,k)-Uhat); axis image; colorbar; set(gca,'YDir','normal');
title('$$u-\hat{u}$$', 'Interpreter', 'latex');
set(gca, 'XTick', []);
set(gca, 'YTick', []);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',16,'FontWeight', 'bold')
%subplot(2,3,4);
nexttile;
imagesc(Vtrue(:,:,k)); axis image; colorbar; set(gca,'YDir','normal');
title(sprintf('True v'));
set(gca, 'XTick', []);
set(gca, 'YTick', []);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',16,'FontWeight', 'bold')
%subplot(2,3,5);
nexttile;
imagesc(Vhat); axis image; colorbar; set(gca,'YDir','normal');
title('Posterior mean v');
set(gca, 'XTick', []);
set(gca, 'YTick', []);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',16,'FontWeight', 'bold')
%subplot(2,3,6);
nexttile;
imagesc(Vtrue(:,:,k)-Vhat); axis image; colorbar; set(gca,'YDir','normal');
title('$$v-\hat{v}$$', 'Interpreter', 'latex');
set(gca, 'XTick', []);
set(gca, 'YTick', []);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',16,'FontWeight', 'bold')
%print(gcf, 'Fig_5.png', '-dpng', '-r600');


% figure('Name','MSE error');
% imagesc(err); axis image; colorbar; set(gca,'YDir','normal');
% set(gca, 'XTick', []);
% set(gca, 'YTick', []);
% box on;
% title('Mean squared error of the field');

a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',16,'FontWeight', 'bold')
%print(gcf, 'Fig_6.png', '-dpng', '-r600');

% Print baseline MSE
%[mse_t, mse_mean] = mse_time_series(Utrue,Vtrue,basis,smooth);
%fprintf('[Baseline] N=%d, mean MSE=%.4g, std(MSE_t)=%.4g\n', N_base, mse_mean, std(mse_t));
end
