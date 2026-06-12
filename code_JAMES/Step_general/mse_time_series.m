function [mse_t, mse_mean] = mse_time_series(Utrue,Vtrue,basis,smooth)
T = size(Utrue,3);
mse_t = zeros(T,1);
for k=1:T
    [Uhat,Vhat] = reconstruct_from_state(smooth.m_smooth{k}, basis);
    mse_t(k) = mean((Utrue(:,:,k)-Uhat).^2 + (Vtrue(:,:,k)-Vhat).^2, 'all');
end
mse_mean = mean(mse_t);
end
