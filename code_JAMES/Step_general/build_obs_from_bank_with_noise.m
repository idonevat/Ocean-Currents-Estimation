function obs = build_obs_from_bank_with_noise(bank, N, sigma_y)
% Take first N vessels from bank (nested), then add N(0, sigma_y^2 I) noise.

obs = build_obs_from_bank(bank, N);   % returns noiseless y in obs.y

T = obs.T;

for k = 1:T
    idx = obs.active{k};
    if isempty(idx)
        obs.y{k} = [];
        obs.R{k} = [];
        continue;
    end

    m  = numel(idx);
    Rk = (sigma_y^2) * eye(2*m);
    eta = sigma_y * randn(2*m, 1);

    obs.y{k} = obs.y{k} + eta;
    obs.R{k} = Rk;
end
end
