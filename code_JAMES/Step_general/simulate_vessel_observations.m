function obs = simulate_vessel_observations(Utrue, Vtrue, params)
%SIMULATE_VESSEL_OBSERVATIONS  Generate synthetic vessel trajectories and vector SOG observations.
%
%   obs = simulate_vessel_observations(Utrue, Vtrue, params)
%
% Inputs:
%   Utrue, Vtrue : Ny x Nx x T arrays of true current components on a grid
%   params : struct with fields (defaults in code)
%       Trajectories:
%         .dx, .dy                 grid spacing (default 1)
%         .N                       number of vessels
%         .dt                      time step
%         .report_p                report probability per vessel per step
%         .speed                   nominal through-water speed for motion (trajectory only)
%         .turn_std                heading random walk std dev (radians/step)
%         .stayoutside             'reflect' (default) or 'wrap'
%
%       STW OU process a_i(t):
%         .ell_v                   OU correlation length
%         .sigma_v                 OU marginal std dev
%         .a0_std                  initial std dev (default sigma_v)
%
%       Measurement noise:
%         .sigma_y                 std dev per component (scalar)
%         .R_i                     optional scalar or 2x2 covariance
%
% Output obs struct:
%   .T, .N, .Nx, .Ny, .dx, .dy, .dt, .t
%   .s        (N x 2 x T) positions [x,y] in grid coordinates (continuous)
%   .theta    (N x T) headings
%   .h        (N x 2 x T) unit heading vectors
%   .a        (N x T) latent STW scalars
%   .active   (T x 1 cell) active vessel indices at each time
%   .y        (T x 1 cell) stacked vector observations (2*m x 1)
%   .R        (T x 1 cell) stacked noise covariances (2*m x 2*m)

%% Sizes
[Ny, Nx, T] = size(Utrue);
assert(all(size(Vtrue) == [Ny, Nx, T]), 'Utrue and Vtrue must match.');

%% Defaults
params = fill_defaults(params, struct( ...
    'dx', 1.0, 'dy', 1.0, ...
    'N', 20, 'dt', 1.0, ...
    'report_p', 0.7, ...
    'speed', 0.8, ...
    'turn_std', 0.15, ...
    'stayoutside', 'reflect', ...
    'ell_v', 10.0, ...
    'sigma_v', 0.3, ...
    'a0_std', [], ...
    'sigma_y', 0.05, ...
    'R_i', [] ...
));

if isempty(params.a0_std), params.a0_std = params.sigma_v; end

N  = params.N;
dt = params.dt;

%% OU coefficients for a_i(t)
alpha = exp(-dt / params.ell_v);
qvar  = (params.sigma_v^2) * (1 - exp(-2*dt / params.ell_v));  % exact discretization

%% Grid vectors for interp2
xg = 1:Nx;
yg = 1:Ny;

%% Allocate containers
s     = zeros(N, 2, T);
theta = zeros(N, T);
h     = zeros(N, 2, T);
a     = zeros(N, T);

%% Initialize positions/headings/a
s(:,1,1) = 1 + (Nx-1) * rand(N,1);
s(:,2,1) = 1 + (Ny-1) * rand(N,1);

theta(:,1) = 2*pi*rand(N,1);
h(:,1,1) = cos(theta(:,1));
h(:,2,1) = sin(theta(:,1));

a(:,1) = params.a0_std * randn(N,1);

%% Simulate forward trajectories and STW
for k = 2:T
    % Heading random walk
    theta(:,k) = theta(:,k-1) + params.turn_std * randn(N,1);
    theta(:,k) = mod(theta(:,k), 2*pi);
    h(:,1,k) = cos(theta(:,k));
    h(:,2,k) = sin(theta(:,k));

    % Propagate positions
    s(:,1,k) = s(:,1,k-1) + params.speed * dt * h(:,1,k);
    s(:,2,k) = s(:,2,k-1) + params.speed * dt * h(:,2,k);

    % Boundary handling
    switch lower(params.stayoutside)
        case 'reflect'
            % reflect in x
            idxL = s(:,1,k) < 1;
            s(idxL,1,k) = 2 - s(idxL,1,k);
            theta(idxL,k) = pi - theta(idxL,k);

            idxR = s(:,1,k) > Nx;
            s(idxR,1,k) = 2*Nx - s(idxR,1,k);
            theta(idxR,k) = pi - theta(idxR,k);

            % reflect in y
            idxB = s(:,2,k) < 1;
            s(idxB,2,k) = 2 - s(idxB,2,k);
            theta(idxB,k) = -theta(idxB,k);

            idxT = s(:,2,k) > Ny;
            s(idxT,2,k) = 2*Ny - s(idxT,2,k);
            theta(idxT,k) = -theta(idxT,k);

            theta(:,k) = mod(theta(:,k), 2*pi);
            h(:,1,k) = cos(theta(:,k));
            h(:,2,k) = sin(theta(:,k));

            % FINAL clamp (important for floating point / edge cases)
            s(:,1,k) = min(max(s(:,1,k), 1), Nx);
            s(:,2,k) = min(max(s(:,2,k), 1), Ny);

        case 'wrap'
            s(:,1,k) = 1 + mod(s(:,1,k)-1, Nx);
            s(:,2,k) = 1 + mod(s(:,2,k)-1, Ny);

        otherwise
            error('Unknown stayoutside option: %s', params.stayoutside);
    end

    % OU propagate STW
    a(:,k) = alpha * a(:,k-1) + sqrt(qvar) * randn(N,1);
end

%% Measurement noise covariance per vessel (2x2)
if isempty(params.R_i)
    Ri = (params.sigma_y^2) * eye(2);
elseif isscalar(params.R_i)
    Ri = (params.R_i^2) * eye(2);
else
    Ri = params.R_i;
    assert(all(size(Ri)==[2,2]), 'R_i must be scalar or 2x2.');
end

% Precompute a noise factor safely (handles sigma_y = 0 too)
if all(Ri(:) == 0)
    Lri = zeros(2,2);
else
    % tiny jitter to avoid numerical issues if Ri is near-singular
    Lri = chol(Ri + 1e-12*eye(2), 'lower');
end

%% Build asynchronous observations per time k
active = cell(T,1);
ycell  = cell(T,1);
Rcell  = cell(T,1);

for k = 1:T
    is_on = (rand(N,1) < params.report_p);
    idx = find(is_on);
    active{k} = idx;

    m = numel(idx);
    if m == 0
        ycell{k} = [];
        Rcell{k} = [];
        continue;
    end

    yk = zeros(2*m, 1);
    Rk = zeros(2*m, 2*m);

    for j = 1:m
        i = idx(j);

        xi = s(i,1,k);
        yi = s(i,2,k);

        % CLAMP before interp2 (prevents NaN / extrapolation issues)
        xi = min(max(xi, 1), Nx);
        yi = min(max(yi, 1), Ny);

        % Interpolate true currents at vessel location
        uik = interp2(xg, yg, Utrue(:,:,k), xi, yi, 'linear');
        vik = interp2(xg, yg, Vtrue(:,:,k), xi, yi, 'linear');

        % Heading vector (unit)
        hik = squeeze(h(i,:,k));   % 1x2

        % Observation mean: y = [u;v] + a*h
        mu = [uik; vik] + a(i,k) * hik(:);

        % Noise
        eta = Lri * randn(2,1);    % becomes zero if Ri=0
        yij = mu + eta;

        yk(2*j-1:2*j) = yij;
        Rk(2*j-1:2*j, 2*j-1:2*j) = Ri;
    end

    ycell{k} = yk;
    Rcell{k} = Rk;
end

%% Package outputs
obs = struct();
obs.N  = N;
obs.T  = T;
obs.Nx = Nx;
obs.Ny = Ny;
obs.dx = params.dx;
obs.dy = params.dy;
obs.dt = dt;
obs.t  = (0:T-1) * dt;

obs.s = s;
obs.theta = theta;
obs.h = h;
obs.a = a;

obs.active = active;
obs.y = ycell;
obs.R = Rcell;

obs.params = params;

end

% function obs = simulate_vessel_observations(Utrue, Vtrue, params)
% %SIMULATE_VESSEL_OBSERVATIONS  Generate synthetic vessel trajectories and SOG.
% %
% %   obs = simulate_vessel_observations(Utrue, Vtrue, params)
% %
% % Inputs:
% %   Utrue, Vtrue : Ny x Nx x T true current components on a regular grid
% %   params : struct with fields
% %       .dx, .dy                 grid spacing (default 1)
% %       .N                       number of vessels
% %       .dt                      time step between frames (in same units as OU)
% %       .report_p                probability a vessel reports at each time step
% %       .speed                   vessel through-water nominal speed (for motion) [grid units / time]
% %       .turn_std                heading random-walk std dev per step (radians)
% %       .stayoutside             'reflect' (default) or 'wrap'
% %
% %       STW / OU process for a_i(t):
% %       .ell_v                   OU correlation length
% %       .sigma_v                 OU marginal std dev
% %       .a0_std                  std dev of initial a_i(0) (default sigma_v)
% %
% %       Measurement noise:
% %       .sigma_y                 std dev of SOG noise per component (scalar)
% %       .R_i                     optional (2x2) per-vessel covariance or scalar
% %
% % Outputs:
% %   obs struct:
% %       .T, .N, .Nx, .Ny, .dx, .dy, .dt
% %       .t            (1 x T) time vector
% %       .s            (N x 2 x T) vessel positions in continuous grid coords [x,y]
% %       .theta        (N x T) headings (radians)
% %       .h            (N x 2 x T) heading unit vectors
% %       .a            (N x T) STW latent scalar along heading
% %       .active       (T x 1 cell) indices of vessels that report at time k
% %       .y            (T x 1 cell) stacked measurements (2*|active| x 1)
% %       .R            (T x 1 cell) stacked noise covariance (2*|active| x 2*|active|)
% %
% % Notes:
% %   - Coordinates: x in [1,Nx], y in [1,Ny], matching interp2 grid indices.
% %   - Current at (x,y) evaluated using bilinear interpolation.
% %   - a_i(t) is OU discretized exactly:
% %       a_{k+1} = exp(-dt/ell_v) a_k + w,  w~N(0, sigma_v^2(1-exp(-2dt/ell_v))).
% 
% %% Sizes
% [Ny, Nx, T] = size(Utrue);
% assert(all(size(Vtrue) == [Ny, Nx, T]), 'Utrue and Vtrue must match.');
% 
% %% Defaults
% params = fill_defaults(params, struct( ...
%     'dx', 1.0, 'dy', 1.0, ...
%     'N', 20, 'dt', 1.0, ...
%     'report_p', 0.7, ...
%     'speed', 0.8, ...
%     'turn_std', 0.15, ...
%     'stayoutside', 'reflect', ...
%     'ell_v', 10.0, ...
%     'sigma_v', 0.3, ...
%     'a0_std', [], ...
%     'sigma_y', 0.05, ...
%     'R_i', [] ...
% ));
% 
% if isempty(params.a0_std), params.a0_std = params.sigma_v; end
% 
% N  = params.N;
% dt = params.dt;
% 
% %% Precompute OU coefficients for STW a_i(t)
% alpha = exp(-dt / params.ell_v);
% qvar  = (params.sigma_v^2) * (1 - exp(-2*dt / params.ell_v));  % exact OU discretization
% 
% %% Grid for interp2 (note: use x=1:Nx, y=1:Ny)
% xg = 1:Nx;
% yg = 1:Ny;
% 
% %% Allocate trajectory containers
% s     = zeros(N, 2, T);   % positions [x,y]
% theta = zeros(N, T);
% h     = zeros(N, 2, T);
% a     = zeros(N, T);
% 
% %% Initialize vessel states
% % positions uniform in interior
% s(:,1,1) = 1 + (Nx-1) * rand(N,1);
% s(:,2,1) = 1 + (Ny-1) * rand(N,1);
% 
% % headings uniform
% theta(:,1) = 2*pi*rand(N,1);
% h(:,1,1) = cos(theta(:,1));
% h(:,2,1) = sin(theta(:,1));
% 
% % STW initial
% a(:,1) = params.a0_std * randn(N,1);
% 
% %% Simulate forward
% for k = 2:T
%     % Heading random walk
%     theta(:,k) = theta(:,k-1) + params.turn_std * randn(N,1);
%     h(:,1,k) = cos(theta(:,k));
%     h(:,2,k) = sin(theta(:,k));
% 
%     % Propagate positions using nominal through-water speed (for trajectory only)
%     s(:,1,k) = s(:,1,k-1) + params.speed * dt * h(:,1,k);
%     s(:,2,k) = s(:,2,k-1) + params.speed * dt * h(:,2,k);
% 
%     % Boundary handling
%     switch lower(params.stayoutside)
%         case 'reflect'
%             % reflect x
%             idxL = s(:,1,k) < 1;  s(idxL,1,k) = 2 - s(idxL,1,k);  theta(idxL,k) = pi - theta(idxL,k);
%             idxR = s(:,1,k) > Nx; s(idxR,1,k) = 2*Nx - s(idxR,1,k); theta(idxR,k) = pi - theta(idxR,k);
%             % reflect y
%             idxB = s(:,2,k) < 1;  s(idxB,2,k) = 2 - s(idxB,2,k);  theta(idxB,k) = -theta(idxB,k);
%             idxT = s(:,2,k) > Ny; s(idxT,2,k) = 2*Ny - s(idxT,2,k); theta(idxT,k) = -theta(idxT,k);
% 
%             % rewrap theta and recompute heading after reflections
%             theta(:,k) = mod(theta(:,k), 2*pi);
%             h(:,1,k) = cos(theta(:,k));
%             h(:,2,k) = sin(theta(:,k));
% 
%         case 'wrap'
%             s(:,1,k) = 1 + mod(s(:,1,k)-1, Nx);
%             s(:,2,k) = 1 + mod(s(:,2,k)-1, Ny);
% 
%         otherwise
%             error('Unknown stayoutside option: %s', params.stayoutside);
%     end
% 
%     % Propagate STW OU process
%     a(:,k) = alpha * a(:,k-1) + sqrt(qvar) * randn(N,1);
% end
% 
% %% Measurement noise covariance per vessel (2x2)
% if isempty(params.R_i)
%     Ri = (params.sigma_y^2) * eye(2);
% elseif isscalar(params.R_i)
%     Ri = (params.R_i^2) * eye(2);
% else
%     Ri = params.R_i;
%     assert(all(size(Ri)==[2,2]), 'R_i must be scalar or 2x2.');
% end
% 
% %% Build asynchronous observations per time k
% active = cell(T,1);
% ycell  = cell(T,1);
% Rcell  = cell(T,1);
% 
% for k = 1:T
%     % Decide which vessels report at time k
%     is_on = (rand(N,1) < params.report_p);
%     idx = find(is_on);
%     active{k} = idx;
% 
%     m = numel(idx);
%     if m == 0
%         ycell{k} = [];
%         Rcell{k} = [];
%         continue;
%     end
% 
%     yk = zeros(2*m, 1);
%     Rk = zeros(2*m, 2*m);
% 
%     for j = 1:m
%         i = idx(j);
% 
%         xi = s(i,1,k);
%         yi = s(i,2,k);
% 
%         % Interpolate true currents at vessel location
%         uik = interp2(xg, yg, Utrue(:,:,k), xi, yi, 'linear', 0.0);
%         vik = interp2(xg, yg, Vtrue(:,:,k), xi, yi, 'linear', 0.0);
% 
%         % Heading vector
%         hik = squeeze(h(i,:,k));   % 1x2
% 
%         % Measurement mean: [u; v] + a*h
%         mu = [uik; vik] + a(i,k) * hik(:);
% 
%         % Add noise
%         eta = chol(Ri,'lower') * randn(2,1);
%         yij = mu + eta;
% 
%         yk(2*j-1:2*j) = yij;
%         Rk(2*j-1:2*j, 2*j-1:2*j) = Ri;
%     end
% 
%     ycell{k} = yk;
%     Rcell{k} = Rk;
% end
% 
% %% Package
% obs = struct();
% obs.N  = N;
% obs.T  = T;
% obs.Nx = Nx;
% obs.Ny = Ny;
% obs.dx = params.dx;
% obs.dy = params.dy;
% obs.dt = dt;
% obs.t  = (0:T-1) * dt;
% 
% obs.s = s;
% obs.theta = theta;
% obs.h = h;
% obs.a = a;
% 
% obs.active = active;
% obs.y = ycell;
% obs.R = Rcell;
% 
% obs.params = params;
% 
% end
% 
% 
