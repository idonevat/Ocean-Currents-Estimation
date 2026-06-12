function bank = simulate_vessels_fullbank(Utrue, Vtrue, params, Nmax)
% Simulate a fixed bank of Nmax vessels (trajectories, headings, STW, report flags, noises),
% so that smaller N is always a subset of larger N (nested design).

[Ny, Nx, T] = size(Utrue);
assert(all(size(Vtrue)==[Ny,Nx,T]), 'Utrue/Vtrue size mismatch');

params = fill_defaults(params, struct( ...
    'dx',1,'dy',1,'dt',1, ...
    'report_p',0.7, 'speed',0.8, 'turn_std',0.12, 'stayoutside','reflect', ...
    'ell_v',15,'sigma_v',0.25,'a0_std',[], ...
    'sigma_y',0.05, 'R_i', [] ));

if isempty(params.a0_std), params.a0_std = params.sigma_v; end
dt = params.dt;

% OU for STW
alpha = exp(-dt/params.ell_v);
qvar  = params.sigma_v^2 * (1 - exp(-2*dt/params.ell_v));

% Measurement noise cov per vessel
if isempty(params.R_i)
    Ri = (params.sigma_y^2+0.000001)*eye(2);
elseif isscalar(params.R_i)
    Ri = (params.R_i^2)*eye(2);
else
    Ri = params.R_i;
end

% Grids for interp2
xg = 1:Nx; yg = 1:Ny;

% Allocate
s     = zeros(Nmax,2,T);
theta = zeros(Nmax,T);
h     = zeros(Nmax,2,T);
a     = zeros(Nmax,T);

% report flags and noise draws (store so nested N uses same realizations)
report_on = rand(Nmax,T) < params.report_p;
eta_draws = randn(Nmax,2,T); % i.i.d. N(0,1) for each vessel/time/component

% init
s(:,1,1) = 1 + (Nx-1)*rand(Nmax,1);
s(:,2,1) = 1 + (Ny-1)*rand(Nmax,1);
theta(:,1) = 2*pi*rand(Nmax,1);
h(:,1,1) = cos(theta(:,1)); h(:,2,1) = sin(theta(:,1));
a(:,1) = params.a0_std*randn(Nmax,1);

% simulate
for k=2:T
    theta(:,k) = theta(:,k-1) + params.turn_std*randn(Nmax,1);
    h(:,1,k) = cos(theta(:,k));
    h(:,2,k) = sin(theta(:,k));

    s(:,1,k) = s(:,1,k-1) + params.speed*dt*h(:,1,k);
    s(:,2,k) = s(:,2,k-1) + params.speed*dt*h(:,2,k);

    switch lower(params.stayoutside)
        case 'reflect'
            idxL = s(:,1,k)<1;  s(idxL,1,k)=2 - s(idxL,1,k);  theta(idxL,k)=pi-theta(idxL,k);
            idxR = s(:,1,k)>Nx; s(idxR,1,k)=2*Nx - s(idxR,1,k); theta(idxR,k)=pi-theta(idxR,k);
            idxB = s(:,2,k)<1;  s(idxB,2,k)=2 - s(idxB,2,k);  theta(idxB,k)=-theta(idxB,k);
            idxT = s(:,2,k)>Ny; s(idxT,2,k)=2*Ny - s(idxT,2,k); theta(idxT,k)=-theta(idxT,k);

            theta(:,k) = mod(theta(:,k), 2*pi);
            h(:,1,k)=cos(theta(:,k)); h(:,2,k)=sin(theta(:,k));
        case 'wrap'
            s(:,1,k) = 1 + mod(s(:,1,k)-1, Nx);
            s(:,2,k) = 1 + mod(s(:,2,k)-1, Ny);
        otherwise
            error('Unknown stayoutside option');
    end

    a(:,k) = alpha*a(:,k-1) + sqrt(qvar)*randn(Nmax,1);
end

% Package full bank
bank = struct();
bank.Nmax = Nmax;
bank.T = T;
bank.Nx = Nx; bank.Ny = Ny;
bank.dx = params.dx; bank.dy = params.dy; bank.dt = dt;
bank.s = s;
bank.theta = theta;
bank.h = h;
bank.a = a;
bank.report_on = report_on;
bank.eta_draws = eta_draws;
bank.Ri = Ri;
bank.params = params;

% Also store truth for convenience
bank.Utrue = Utrue;
bank.Vtrue = Vtrue;
bank.xg = xg; bank.yg = yg;
end
