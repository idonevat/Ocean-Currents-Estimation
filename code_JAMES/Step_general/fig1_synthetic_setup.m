function fig1_synthetic_setup(Utrue, Vtrue, obs, t0)
%FIG1_SYNTHETIC_SETUP  Figure 1: field + trajectories + observations sanity check.
%
% Inputs:
%   Utrue,Vtrue : Ny x Nx x T
%   obs         : struct from simulate_vessel_observations (or bank-based obs)
%   t0          : time index (1..T). If empty, chooses mid-time.

[Ny,Nx,T] = size(Utrue);
if nargin < 4 || isempty(t0)
    t0 = round(T/2);
end

% --- Background fields
speed0 = hypot(Utrue(:,:,t0), Vtrue(:,:,t0));              % |u|
speed_mean = mean(hypot(Utrue, Vtrue), 3);                 % time-avg |u| (nice for traj panel)

% --- Vessel positions at t0
N = obs.N;
x0 = squeeze(obs.s(:,1,t0));
y0 = squeeze(obs.s(:,2,t0));

% --- Build measured SOG vectors at t0 for active vessels
idx = obs.active{t0};
yk  = obs.y{t0};
if isempty(idx)
    warning('No active vessels at t0=%d. Choose a different t0.', t0);
    idx = 1:min(N,5);
    yk = nan(2*numel(idx),1);
end

% parse stacked y: [u1;v1; u2;v2; ...]
m = numel(idx);
yvec = reshape(yk, 2, []);   % 2 x m
y_u = yvec(1,:); y_v = yvec(2,:);

% --- Quiver field (downsample for readability)
ds = 4;  % adjust
[xg,yg] = meshgrid(1:ds:Nx, 1:ds:Ny);
Uq = Utrue(1:ds:end, 1:ds:end, t0);
Vq = Vtrue(1:ds:end, 1:ds:end, t0);

% --- Pick one vessel for timeseries
i_show = idx(1);
% measured speed magnitude over time when active
sog_mag = nan(T,1);
stw_a   = obs.a(i_show,:).';     % latent a_i(t)
u_mag   = nan(T,1);

for k = 1:T
    % local true current magnitude along its path
    xi = obs.s(i_show,1,k);
    yi = obs.s(i_show,2,k);
    uik = interp2(1:Nx, 1:Ny, Utrue(:,:,k), xi, yi, 'linear', NaN);
    vik = interp2(1:Nx, 1:Ny, Vtrue(:,:,k), xi, yi, 'linear', NaN);
    u_mag(k) = hypot(uik, vik);

    % measured SOG magnitude only when active
    idxk = obs.active{k};
    if ~isempty(idxk)
        jj = find(idxk == i_show, 1);
        if ~isempty(jj)
            yk = obs.y{k};
            yij = yk(2*jj-1:2*jj);
            sog_mag(k) = norm(yij);
        end
    end
end

% % --- Plot
% figure('Name','Figure 1: Synthetic setup','Color','w');
% tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
% 
% % (a) True field speed + quiver
% nexttile;
% imagesc(speed0); axis image; set(gca,'YDir','normal');
% title(sprintf('(a) True speed |u(s,t)| at t=%d', t0));
% colorbar;
% hold on;
% quiver(xg, yg, Uq, Vq, 'k'); % auto scale; OK for sanity check
% hold off;
% 
% % (b) Trajectories overlay
% nexttile;
% imagesc(speed_mean); axis image; set(gca,'YDir','normal');
% title('(b) Vessel trajectories over mean speed');
% colorbar;
% hold on;
% for i = 1:N
%     plot(squeeze(obs.s(i,1,:)), squeeze(obs.s(i,2,:)), '-', 'LineWidth', 1);
% end
% plot(x0, y0, 'k.', 'MarkerSize', 12);
% hold off;
% 
% % (c) Observations (SOG vectors) at t0
% nexttile;
% imagesc(speed0); axis image; set(gca,'YDir','normal');
% %title('(c) SOG observations at t0 (active vessels)');
% title(sprintf('(c) SOG observations at t=%d', t0));
% colorbar;
% hold on;
% plot(x0, y0, 'w.', 'MarkerSize', 8); % all vessels
% % active only
% quiver(x0(idx), y0(idx), y_u(:), y_v(:), 0, 'w', 'LineWidth', 1.5);
% plot(x0(idx), y0(idx), 'wo', 'MarkerSize', 6, 'LineWidth', 1.0);
% hold off;
% sog_mag1=fillmissing (sog_mag, 'movmean', 5);
% 
% % (d) Timeseries for one vessel
% nexttile;
% plot(obs.t, sog_mag1, 'LineWidth', 1.5); hold on;
% plot(obs.t, u_mag,   'LineWidth', 1.5);
% plot(obs.t, abs(stw_a), 'LineWidth', 1.5);
% grid on;
% xlabel('time'); ylabel('speed magnitude');
% title(sprintf('(d) Vessel %d: |SOG|, |u|, |a|', i_show));
% legend('|SOG|','|u(s_i(t),t)|','|a_i(t)|','Location','best');
% hold off;


% --- Plot
figure('Units','inches','Position',[1 1 12 6]);
t = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
% (a) True field speed + quiver
nexttile;
h=imagesc(speed0); axis image; set(gca,'YDir','normal');
title(sprintf('True speed |u(s,t)| at t=%d', t0));
colorbar;
hold on;
quiver(xg, yg, Uq, Vq, 'k'); % auto scale; OK for sanity check
hold off;
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 20);
set(h, 'AlphaData', 0.8); % Apply transparency
set(gca, 'XTick', []);
set(gca, 'YTick', []);
box on;
% (b) Trajectories overlay
nexttile;
h=imagesc(speed_mean); axis image; set(gca,'YDir','normal');
title('Vessel trajectories over mean speed');
colorbar;
hold on;
for i = 1:N
    plot(squeeze(obs.s(i,1,:)), squeeze(obs.s(i,2,:)), '-', 'LineWidth', 3);
end
plot(x0, y0, 'k.', 'MarkerSize', 12);
hold off;
set(h, 'AlphaData', 0.8); % Apply transparency
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 20);
set(gca, 'XTick', []);
set(gca, 'YTick', []);
box on;
%print(gcf, 'Fig_1.png', '-dpng', '-r600');
%%%%%%%%%%%%%%%%%
sog_mag1=fillmissing (sog_mag, 'movmean', 5);
sog_mag1=sog_mag;
% figure('Units','inches','Position',[1 1 12 6]);
% tiledlayout(1,1,'TileSpacing','compact','Padding','compact');
% 
% nexttile;
% plot(obs.t, sog_mag1, 'LineWidth', 2.5); hold on;
% plot(obs.t, u_mag,   'LineWidth', 2.5);
% plot(obs.t, abs(stw_a), 'LineWidth', 2.5);
% grid on;
% xlabel('Time'); ylabel('Speed magnitude');
% title(sprintf('|SOG|, |u|, |a| of Vessel 1'));
% legend('|SOG|','|u(s_i(t),t)|','|a_i(t)|', 'FontSize', 20, 'Location', 'northeast');
% hold off;s
% set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 20);
% box on;
% a = get(gca,'XTickLabel');
% set(gca,'XTickLabel',a,'FontName','Times','fontsize',18,'FontWeight', 'bold')
% %print(gcf, 'Fig_2.png', '-dpng', '-r600');
% end
