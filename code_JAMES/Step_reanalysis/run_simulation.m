load('reanalysis_makassar')
Urean = reshape(u_reanalysis,108,36,366);
Vrean = reshape(v_reanalysis,108,36,366);

% Urean, Vrean: nx x ny x T
[nx,ny,T] = size(Urean);

% Remove temporal mean at each grid cell (recommended)
Ubar = mean(Urean, 3, 'omitnan');
Vbar = mean(Vrean, 3, 'omitnan');

Uprime = Urean - Ubar;
Vprime = Vrean - Vbar;

% Optional: remove seasonal cycle (if 1 year daily and strong seasonality)
% day = (1:T)';  % if daily
% (skip unless needed)
maxLagX = min(40, ny-1);      % in grid cells (columns)
Cx_u = nan(maxLagX+1,1);
Cx_v = nan(maxLagX+1,1);

for lag = 0:maxLagX
    % pairs: (i,j) with (i,j+lag)
    A_u = Uprime(:,1:ny-lag,:); 
    B_u = Uprime(:,1+lag:ny,:);
    A_v = Vprime(:,1:ny-lag,:); 
    B_v = Vprime(:,1+lag:ny,:);

    au = A_u(:); bu = B_u(:);
    av = A_v(:); bv = B_v(:);

    masku = isfinite(au) & isfinite(bu);
    maskv = isfinite(av) & isfinite(bv);

    % normalized correlation (centered)
    au = au(masku); bu = bu(masku);
    av = av(maskv); bv = bv(maskv);

    au = au - mean(au); bu = bu - mean(bu);
    av = av - mean(av); bv = bv - mean(bv);

    Cx_u(lag+1) = (au' * bu) / sqrt((au'*au) * (bu'*bu));
    Cx_v(lag+1) = (av' * bv) / sqrt((av'*av) * (bv'*bv));
end

% Convert lag to distance if you know dx (km)
dx = 10; % <-- set your spacing (km); otherwise comment out and plot lag
distX = (0:maxLagX)' * dx;

maxLagY = min(40, nx-1);      % in grid cells (rows)
Cy_u = nan(maxLagY+1,1);
Cy_v = nan(maxLagY+1,1);

for lag = 0:maxLagY
    % pairs: (i,j) with (i+lag,j)
    A_u = Uprime(1:nx-lag,:,:); 
    B_u = Uprime(1+lag:nx,:,:);
    A_v = Vprime(1:nx-lag,:,:); 
    B_v = Vprime(1+lag:nx,:,:);

    au = A_u(:); bu = B_u(:);
    av = A_v(:); bv = B_v(:);

    masku = isfinite(au) & isfinite(bu);
    maskv = isfinite(av) & isfinite(bv);

    au = au(masku); bu = bu(masku);
    av = av(maskv); bv = bv(maskv);

    au = au - mean(au); bu = bu - mean(bu);
    av = av - mean(av); bv = bv - mean(bv);

    Cy_u(lag+1) = (au' * bu) / sqrt((au'*au) * (bu'*bu));
    Cy_v(lag+1) = (av' * bv) / sqrt((av'*av) * (bv'*bv));
end

dy = 10; % <-- set your spacing (km)
distY = (0:maxLagY)' * dy;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
display('Running figure 5')
figure('Units','inches','Position',[1 1 12 6]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
plot(distX, Cx_u, '-o', distX, Cx_v, '-o'); grid on;
xlabel('Distance (km)'); ylabel('Correlation');
legend('u','v','Location','best');
title('Empirical zonal spatial correlation');
grid on;
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 14);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',14,'FontWeight', 'bold');
nexttile;
plot(distY, Cy_u, '-o', distY, Cy_v, '-o'); grid on;
xlabel('Distance (km)'); ylabel('Correlation');
legend('u','v','Location','best');
title('Empirical meridional spatial correlation');
grid on;
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 14);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',14,'FontWeight', 'bold')
%print(gcf, 'Fig_1_reanalysis.png', '-dpng', '-r600');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


thr = exp(-1); % or 0.5

ix_u = find(Cx_u <= thr, 1, 'first');  Lx_u = distX(ix_u);
ix_v = find(Cx_v <= thr, 1, 'first');  Lx_v = distX(ix_v);

iy_u = find(Cy_u <= thr, 1, 'first');  Ly_u = distY(iy_u);
iy_v = find(Cy_v <= thr, 1, 'first');  Ly_v = distY(iy_v);

fprintf('Corr length (1/e): Lx_u=%.2f km, Lx_v=%.2f km, Ly_u=%.2f km, Ly_v=%.2f km\n', ...
    Lx_u, Lx_v, Ly_u, Ly_v);

% Spatial mean time series (omit NaNs)
u_mean = squeeze(mean(Uprime, [1 2], 'omitnan'));  % T x 1
v_mean = squeeze(mean(Vprime, [1 2], 'omitnan'));

maxLagT = min(60, T-1); % in days if daily

Ru = xcorr(u_mean - mean(u_mean,'omitnan'), maxLagT, 'coeff');
Rv = xcorr(v_mean - mean(v_mean,'omitnan'), maxLagT, 'coeff');

lags = (-maxLagT:maxLagT)';
Ru_pos = Ru(lags>=0); Rv_pos = Rv(lags>=0);
tau = lags(lags>=0); % 0..maxLagT

% figure('Name','Temporal autocorrelation');
% plot(tau, Ru_pos, '-o', tau, Rv_pos, '-o'); grid on;
% xlabel('Lag (days)'); ylabel('Autocorrelation');
% legend('u mean','v mean','Location','best');
% title('Temporal autocorrelation of domain-mean anomalies');

% decorrelation time (1/e)
thr = exp(-1);
tu = find(Ru_pos <= thr, 1, 'first') - 1;
tv = find(Rv_pos <= thr, 1, 'first') - 1;
%fprintf('Decorrelation lag (1/e): u=%d days, v=%d days\n', tu, tv);

maxLagT = min(60, T-1);
Ru_map = nan(nx,ny,maxLagT+1);
Rv_map = nan(nx,ny,maxLagT+1);

for i = 1:nx
    for j = 1:ny
        xu = squeeze(Uprime(i,j,:));
        xv = squeeze(Vprime(i,j,:));

        if sum(isfinite(xu)) > maxLagT+5
            xu = xu - mean(xu,'omitnan');
            c = xcorr(xu, maxLagT, 'coeff');
            Ru_map(i,j,:) = c(maxLagT+1:end); % nonnegative lags
        end
        if sum(isfinite(xv)) > maxLagT+5
            xv = xv - mean(xv,'omitnan');
            c = xcorr(xv, maxLagT, 'coeff');
            Rv_map(i,j,:) = c(maxLagT+1:end);
        end
    end
end

Ru_avg = squeeze(mean(Ru_map, [1 2], 'omitnan')); % (maxLagT+1)x1
Rv_avg = squeeze(mean(Rv_map, [1 2], 'omitnan'));

tau = (0:maxLagT)';

% figure('Name','Temporal autocorrelation (avg over cells)');
% plot(tau, Ru_avg, '-o', tau, Rv_avg, '-o'); grid on;
% xlabel('Lag (days)'); ylabel('Autocorrelation');
% legend('u','v','Location','best');
% title('Average temporal autocorrelation across grid cells');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
display('Running figure 6')
figure('Units','inches','Position',[1 1 12 6]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
plot(tau, Ru_pos, '-o', tau, Rv_pos, '-o'); grid on;
xlabel('Lag (days)'); ylabel('Autocorrelation');
legend('u mean','v mean','Location','best');
title('Temporal autocorrelation of domain-mean anomalies');
grid on;
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 14);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',14,'FontWeight', 'bold');
nexttile;
plot(tau, Ru_avg, '-o', tau, Rv_avg, '-o'); grid on;
xlabel('Lag (days)'); ylabel('Autocorrelation');
legend('u','v','Location','best');
title('Average temporal autocorrelation across grid cells');
grid on;
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 14);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',14,'FontWeight', 'bold')
%print(gcf, 'Fig_2_reanalysis.png', '-dpng', '-r600');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%




% Build data matrix X: (2*nx*ny) x T
X = zeros(2*nx*ny, T, 'double');
for t = 1:T
    ut = Uprime(:,:,t); vt = Vprime(:,:,t);
    X(:,t) = [ut(:); vt(:)];
end

% Remove any remaining global mean across time
X = X - mean(X, 2, 'omitnan');

% Handle NaNs by filling with 0 after mean-removal (simple)
X(~isfinite(X)) = 0;

% POD via SVD
[U,S,~] = svd(X, 'econ');
sing = diag(S);
lambda = sing.^2 / (T-1);                % eigenvalues of covariance in snapshot space
frac = lambda / sum(lambda);
cumfrac = cumsum(frac);

% figure('Name','POD spectrum');
% semilogy(frac, '-o'); grid on;
% xlabel('Mode index i'); ylabel('Explained variance fraction (\lambda_i / \sum_j \lambda_j)');
% title('POD/KL eigenvalue spectrum');
%
% figure('Name','POD cumulative variance');
% plot(cumfrac, '-o'); grid on;
% xlabel('Number of modes r'); ylabel('Cumulative explained variance');
% title('Cumulative variance captured by leading modes');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
display('Running figure 7')
figure('Units','inches','Position',[1 1 12 6]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
semilogy(frac(1:360), '-o'); grid on;
xlabel('Mode index i');
ylabel('Explained variance fraction');
title('POD/KL eigenvalue spectrum');
grid on;
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 14);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',14,'FontWeight', 'bold');
nexttile;
plot(cumfrac, '-o'); grid on;
xlabel('Number of modes r'); ylabel('Cumulative explained variance');
title('Cumulative variance captured by leading modes');
grid on;
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 14);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',14,'FontWeight', 'bold')
%print(gcf, 'Fig_3_reanalysis.png', '-dpng', '-r600');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Choose r for (say) 90% or 95%
r90 = find(cumfrac >= 0.90, 1, 'first');
r95 = find(cumfrac >= 0.95, 1, 'first');
%fprintf('Modes for 90%%: r=%d, for 95%%: r=%d\n', r90, r95);


r = 50;                 % choose
Phi = U(:,1:r);         % (2*nx*ny) x r
a = Phi' * X;           % r x T  (modal coefficients)

% Autocorrelation of first few modes
maxLagT = min(60, T-1);
modesToPlot = 5;


% AR(1) fit: a_{t+1} ≈ alpha a_t + eps (per mode)
alpha = nan(r,1);
sigma_eps = nan(r,1);
for k = 1:r
    x = a(k,1:end-1)'; y = a(k,2:end)';
    alpha(k) = (x' * y) / (x' * x + 1e-12);
    epsk = y - alpha(k)*x;
    sigma_eps(k) = std(epsk);
end

% figure('Name','AR(1) coefficients');
% plot(alpha, '-o'); grid on;
% xlabel('Mode index'); ylabel('\alpha');
% title('Estimated AR(1) coefficients for modal dynamics');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
display('Running figure 8')
figure('Units','inches','Position',[1 1 12 6]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
hold on; grid on;
tau = (0:maxLagT)';
for k = 1:modesToPlot
    ak = a(k,:)';
    ak = ak - mean(ak);
    c = xcorr(ak, maxLagT, 'coeff');
    cpos = c(maxLagT+1:end);
    plot(tau, cpos, '-o');
end
xlabel('Lag (days)'); ylabel('Autocorrelation');
title('Autocorrelation of leading modal coefficients');
legend(arrayfun(@(k)sprintf('mode %d',k),1:modesToPlot,'UniformOutput',false), ...
    'Location','best');
hold off;
grid on;
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 14);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',14,'FontWeight', 'bold');
nexttile;
plot(alpha, '-o'); grid on;
xlabel('Mode index'); ylabel('\alpha');
title('Estimated AR(1) coefficients for modal dynamics');

grid on;
set(findall(gcf, 'Type', 'text'), 'FontWeight', 'bold','FontName', 'Times New Roman', 'FontSize', 14);
box on;
a = get(gca,'XTickLabel');
set(gca,'XTickLabel',a,'FontName','Times','fontsize',14,'FontWeight', 'bold')
%print(gcf, 'Fig_4_reanalysis.png', '-dpng', '-r600');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%