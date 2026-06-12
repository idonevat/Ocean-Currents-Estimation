function filt = run_augmented_kf(obs, basis, params_flow, params_obs)
% Kalman filter for z=[alpha; a] with time-varying measurements.

r = size(basis.Phi_u,2);
N = obs.N;
dt = obs.dt;

model = build_AQ(r, N, dt, params_flow, params_obs);
A = model.A; Q = model.Q; nz = model.nz;

T = obs.T;

% Prior (simple, tune as desired)
m0 = zeros(nz,1);
P0 = blkdiag(params_flow.sigma_t^2 * eye(r), params_obs.sigma_v^2 * eye(N));

m_pred = cell(T,1); P_pred = cell(T,1);
m_filt = cell(T,1); P_filt = cell(T,1);

m_prev = m0; P_prev = P0;

for k=1:T
    % Predict
    if k==1
        mp = m_prev;
        Pp = P_prev;
    else
        mp = A*m_prev;
        Pp = A*P_prev*A' + Q;
    end
    m_pred{k} = mp; P_pred{k} = Pp;

    % Update if any measurements
    meas = build_measurement(obs, basis, k);
    H = meas.H; y = meas.y; R = meas.R;

    if isempty(y)
        mf = mp; Pf = Pp;
    else
        S = H*Pp*H' + R;
        K = (Pp*H') / S;
        innov = y - H*mp;
        mf = mp + K*innov;
        Pf = (eye(nz) - K*H)*Pp;
        Pf = (Pf + Pf')/2; % symmetrize
    end

    m_filt{k} = mf; P_filt{k} = Pf;

    m_prev = mf; P_prev = Pf;
end

filt = struct();
filt.model = model;
filt.m_pred = m_pred; filt.P_pred = P_pred;
filt.m_filt = m_filt; filt.P_filt = P_filt;
end
