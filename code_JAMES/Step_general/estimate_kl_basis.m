function basis = estimate_kl_basis(Uhist, Vhist, r_max, opts)
%ESTIMATE_KL_BASIS  Empirical KL/EOF basis from historical u(s,t) snapshots.
%
%   basis = estimate_kl_basis(Uhist, Vhist, r_max, opts)
%
% Inputs:
%   Uhist, Vhist : Ny x Nx x T arrays (historical snapshots of u and v)
%   r_max        : number of modes to return
%   opts         : optional struct
%       .use_svds     (default true)  : use svds for top modes
%       .demean       (default true)  : remove temporal mean at each grid point
%       .weights      (Ny x Nx)       : spatial weights (e.g. cell area). If
%                                      provided, modes are orthonormal in
%                                      weighted inner product.
%       .center_time  (default false) : also remove mean over space each time
%                                      (rarely needed; keep false)
%
% Output struct 'basis':
%   .Phi_u      : (M x r_max) u-component spatial modes (vectorized)
%   .Phi_v      : (M x r_max) v-component spatial modes (vectorized)
%   .Phi_grid_u : (Ny x Nx x r_max) u-modes on grid
%   .Phi_grid_v : (Ny x Nx x r_max) v-modes on grid
%   .lambda     : (r_max x 1) empirical eigenvalues ("energy") per mode
%   .mean_u     : (Ny x Nx) temporal mean field of u (if demean)
%   .mean_v     : (Ny x Nx) temporal mean field of v (if demean)
%   .info       : struct with sizes and settings
%
% Notes:
%   - Data matrix is Y = [Uh, Vh] where Uh,Vh are (M x T).
%   - We compute left singular vectors of Y (size M x 2T). Each mode i is a
%     spatial pattern shared across u/v via stacking; we then split it into
%     u- and v-components.
%   - Scaling: if Y has columns as samples, then sample covariance is
%       C = (1/(2T)) * Y * Y'
%     Eigenvalues of C are lambda_i = (s_i^2)/(2T), where s_i are singular values.

if nargin < 4, opts = struct(); end
opts = fill_defaults(opts, struct( ...
    'use_svds', true, ...
    'demean', true, ...
    'weights', [], ...
    'center_time', false));

[Ny, Nx, T] = size(Uhist);
assert(all(size(Vhist) == [Ny, Nx, T]), 'Uhist and Vhist must match size.');
M = Ny * Nx;

% Reshape to (M x T)
Uh = reshape(Uhist, M, T);
Vh = reshape(Vhist, M, T);

% Optional temporal mean removal at each grid point
mean_u = zeros(Ny, Nx);
mean_v = zeros(Ny, Nx);
if opts.demean
    mu_u = mean(Uh, 2);
    mu_v = mean(Vh, 2);
    Uh = Uh - mu_u;
    Vh = Vh - mu_v;
    mean_u = reshape(mu_u, Ny, Nx);
    mean_v = reshape(mu_v, Ny, Nx);
end

% Optional: remove spatial mean per time (usually keep false)
if opts.center_time
    Uh = Uh - mean(Uh, 1);
    Vh = Vh - mean(Vh, 1);
end

% Build stacked data matrix: (2M x T) or (M x 2T)?
% We want modes in physical space for u and v separately.
% A clean approach: stack components vertically and keep T samples:
%   Y = [Uh; Vh]  => (2M x T)
Y = [Uh; Vh];      % size (2M x T)

% Weighted inner product (optional):
% if weights W(s) are provided, orthonormality is with respect to
%   <f,g>_W = sum_s W(s) f(s) g(s)
% Implement via premultiplying by sqrt(W) in the data matrix.
W = opts.weights;
if ~isempty(W)
    assert(all(size(W) == [Ny, Nx]), 'opts.weights must be Ny x Nx.');
    w = reshape(W, M, 1);
    w = max(w, 0);
    sqrtw = sqrt(w);

    % Apply weights to both u and v blocks
    Y = [diag(sqrtw)*Uh; diag(sqrtw)*Vh];   %#ok<MINV> (diag used once; OK for M=6400)
    % For performance, avoid diag:
    % Y = [Uh.*sqrtw; Vh.*sqrtw];
end

% Compute leading r_max left singular vectors of Y
% Y is (2M x T). Here 2M=12800 and T=500. svd is feasible; svds is faster.
if opts.use_svds
    % svds returns U,S,V for largest singular values
    [U, S, ~] = svds(Y, r_max);
    s = diag(S);
else
    [Ufull, Sfull, ~] = svd(Y, 'econ'); % Ufull: (2M x T)
    U = Ufull(:, 1:r_max);
    s = diag(Sfull);
    s = s(1:r_max);
end

% Convert singular values to empirical eigenvalues of covariance
% Sample covariance: C = (1/T) Y Y'  (if samples are columns)
% => eigenvalues = s_i^2 / T
lambda = (s.^2) / T;

% If weighted: unweight the modes so Phi are in original (unweighted) space
Phi = U;
if ~isempty(W)
    w = reshape(W, M, 1);
    sqrtw = sqrt(max(w,0)) + eps;

    Phi_u_w = Phi(1:M, :);
    Phi_v_w = Phi(M+1:2*M, :);

    Phi_u = Phi_u_w ./ sqrtw;   % elementwise divide each row
    Phi_v = Phi_v_w ./ sqrtw;
else
    Phi_u = Phi(1:M, :);
    Phi_v = Phi(M+1:2*M, :);
end

% Normalize modes to have unit L2 norm per component-stack (optional but nice)
% Ensure [Phi_u; Phi_v] columns have norm 1 (in unweighted space)
for i = 1:r_max
    col = [Phi_u(:,i); Phi_v(:,i)];
    nrm = norm(col);
    if nrm > 0
        Phi_u(:,i) = Phi_u(:,i) / nrm;
        Phi_v(:,i) = Phi_v(:,i) / nrm;
    end
end


% --- Recompute lambda to match the FINAL normalized stacked modes ---
Phi_stack = [Phi_u; Phi_v];    % (2M x r_max)

% Build unweighted anomalies consistent with the modes (demean + optional center_time)
Uh0 = reshape(Uhist, M, T);
Vh0 = reshape(Vhist, M, T);

if opts.demean
    Uh0 = Uh0 - mean(Uh0, 2);
    Vh0 = Vh0 - mean(Vh0, 2);
end
if opts.center_time
    Uh0 = Uh0 - mean(Uh0, 1);
    Vh0 = Vh0 - mean(Vh0, 1);
end

Y0 = [Uh0; Vh0];               % (2M x T)

Acoeff = Phi_stack' * Y0;      % (r_max x T)
lambda = mean(Acoeff.^2, 2);   % (r_max x 1), sample var of coefficients

% Package outputs
basis = struct();
basis.Phi_u = Phi_u;
basis.Phi_v = Phi_v;
basis.Phi_grid_u = reshape(Phi_u, Ny, Nx, r_max);
basis.Phi_grid_v = reshape(Phi_v, Ny, Nx, r_max);
basis.lambda = lambda(:);
basis.mean_u = mean_u;
basis.mean_v = mean_v;
basis.info = struct('Ny',Ny,'Nx',Nx,'T',T,'M',M,'r_max',r_max,'opts',opts);

end


