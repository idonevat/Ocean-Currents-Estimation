function meas = build_measurement(obs, basis, k)
% Build stacked measurement at time k for active vessels only.
% Returns Hk, ytilde, Rk, and active indices.

idx = obs.active{k};
m = numel(idx);

if m==0
    meas.H = zeros(0, basis.r + obs.N);
    meas.y = zeros(0,1);
    meas.R = zeros(0,0);
    meas.active = idx;
    return;
end

r  = size(basis.Phi_u,2);  % Phi_u is (M x r)
N  = obs.N;

Hk = zeros(2*m, r+N);
yk = obs.y{k};
Rk = obs.R{k};

% grid for interpolation
Nx = obs.Nx; Ny = obs.Ny;
xg = 1:Nx; yg = 1:Ny;

% mean fields
Mu = basis.mean_u;  % Ny x Nx
Mv = basis.mean_v;

% basis modes on grid (Ny x Nx x r)
PhiU = basis.Phi_grid_u;
PhiV = basis.Phi_grid_v;

ytilde = zeros(2*m,1);

for j=1:m
    i = idx(j);
    xi = obs.s(i,1,k);
    yi = obs.s(i,2,k);

    % subtract mean at vessel location
    mu_u = interp2(xg, yg, Mu, xi, yi, 'linear', 0.0);
    mu_v = interp2(xg, yg, Mv, xi, yi, 'linear', 0.0);

    yij = yk(2*j-1:2*j);
    ytilde(2*j-1:2*j) = yij - [mu_u; mu_v];

    % Build Bi,k row block (2 x r): interpolate each mode at (xi,yi)
    Bu = zeros(1,r);
    Bv = zeros(1,r);
    for q=1:r
        Bu(q) = interp2(xg, yg, PhiU(:,:,q), xi, yi, 'linear', 0.0);
        Bv(q) = interp2(xg, yg, PhiV(:,:,q), xi, yi, 'linear', 0.0);
    end
    Bik = [ (Bu); (Bv) ]; % 2 x r

    % Put into H
    row = 2*j-1:2*j;
    Hk(row, 1:r) = Bik;

    % heading column for this vessel's a_i
    hik = squeeze(obs.h(i,:,k)).'; % 2x1
    Hk(row, r+i) = hik;
end

meas = struct();
meas.H = Hk;
meas.y = ytilde;
meas.R = Rk;
meas.active = idx;
end
