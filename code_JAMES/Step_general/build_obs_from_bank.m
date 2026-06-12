function obs = build_obs_from_bank(bank, N)
% Build obs struct using the first N vessels from the bank (nested by construction).

N = min(N, bank.Nmax);
T = bank.T; Nx = bank.Nx; Ny = bank.Ny;

active = cell(T,1);
ycell  = cell(T,1);
Rcell  = cell(T,1);

for k=1:T
    is_on = bank.report_on(1:N,k);
    idx = find(is_on);
    active{k} = idx;

    m = numel(idx);
    if m==0
        ycell{k} = [];
        Rcell{k} = [];
        continue;
    end

    yk = zeros(2*m,1);
    Rk = zeros(2*m,2*m);

    for j=1:m
        i = idx(j);

        xi = bank.s(i,1,k);
        yi = bank.s(i,2,k);

        uik = interp2(bank.xg, bank.yg, bank.Utrue(:,:,k), xi, yi, 'linear', 0);
        vik = interp2(bank.xg, bank.yg, bank.Vtrue(:,:,k), xi, yi, 'linear', 0);

        hik = squeeze(bank.h(i,:,k)); % 1x2
        mu  = [uik; vik] + bank.a(i,k)*hik(:);

        eta = chol(bank.Ri,'lower') * squeeze(bank.eta_draws(i,:,k))';
        yij = mu + eta;

        yk(2*j-1:2*j) = yij;
        Rk(2*j-1:2*j,2*j-1:2*j) = bank.Ri;
    end

    ycell{k} = yk;
    Rcell{k} = Rk;
end

obs = struct();
obs.N  = N;
obs.T  = T;
obs.Nx = Nx;
obs.Ny = Ny;
obs.dx = bank.dx; obs.dy = bank.dy;
obs.dt = bank.dt;
obs.t  = (0:T-1)*bank.dt;

obs.s = bank.s(1:N,:,:);
obs.theta = bank.theta(1:N,:);
obs.h = bank.h(1:N,:,:);
obs.a = bank.a(1:N,:);

obs.active = active;
obs.y = ycell;
obs.R = Rcell;

obs.params = bank.params;
obs.params.N = N;
end
