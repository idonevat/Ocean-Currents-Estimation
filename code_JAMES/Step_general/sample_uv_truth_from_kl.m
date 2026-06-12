function [U,V,alpha] = sample_uv_truth_from_kl(basis, params)
% Generate truth exactly in the KL subspace using OU dynamics

[Ny,Nx,r] = size(basis.Phi_grid_u);
T  = params.T;
dt = params.dt;

ell = params.ell_t;
sig = params.sigma_t;

A = exp(-dt/ell);
q = sig^2 * (1 - exp(-2*dt/ell));

alpha = zeros(r,T);
alpha(:,1) = sig*randn(r,1);
for k=2:T
    alpha(:,k) = A*alpha(:,k-1) + sqrt(q)*randn(r,1);
end

U = zeros(Ny,Nx,T);
V = zeros(Ny,Nx,T);
for k=1:T
    Uk = basis.mean_u;
    Vk = basis.mean_v;
    for i=1:r
        Uk = Uk + basis.Phi_grid_u(:,:,i)*alpha(i,k);
        Vk = Vk + basis.Phi_grid_v(:,:,i)*alpha(i,k);
    end
    temp_U = Uk;
    temp_V = Vk;

%%%%%%%%%%%%%%%%%%%%%%%
 curPower = mean(temp_U(:).^2 + temp_V(:).^2);
 targetPower = 2;   
 scale = sqrt(targetPower / (curPower + eps));
 U(:,:,k) = temp_U * scale;
 V(:,:,k) =  temp_V * scale;
%%%%%%%%%%%%%%%%%%%%%%%%

end
end
