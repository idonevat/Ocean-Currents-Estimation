function model = build_AQ(r, N, dt, params_flow, params_obs)
% Returns model.A, model.Q, and index map for z=[alpha; a].

params_flow = fill_defaults(params_flow, struct('ell_t',6,'sigma_t',1));
params_obs  = fill_defaults(params_obs,  struct('ell_v',10,'sigma_v',0.3));

ell_t = params_flow.ell_t;  sig_t = params_flow.sigma_t;
ell_v = params_obs.ell_v;   sig_v = params_obs.sigma_v;

g_alpha = exp(-dt/ell_t);
q_alpha = sig_t^2 * (1 - exp(-2*dt/ell_t));

g_a = exp(-dt/ell_v);
q_a = sig_v^2 * (1 - exp(-2*dt/ell_v));

A = blkdiag(g_alpha*eye(r), g_a*eye(N));
Q = blkdiag(q_alpha*eye(r), q_a*eye(N));

model = struct();
model.r = r; model.N = N; model.dt = dt;
model.A = A; model.Q = Q;
model.idx.alpha = 1:r;
model.idx.a     = r + (1:N);
model.nz = r + N;
end
