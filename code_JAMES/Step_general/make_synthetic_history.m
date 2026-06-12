%% ============================================================
function [Uhist, Vhist] = make_synthetic_history(params_OU,params_grid, params_hist, r)

% OU coefficients to create temporal correlation in history
ell = params_OU.ell; 
dt = params_hist.dt; 
sig = params_OU.sig;



Nx = params_grid.Nx; Ny = params_grid.Ny;
T  = params_hist.T;

% Make r smooth spatial modes by blurring random fields
PhiU = zeros(Ny,Nx,r);
PhiV = zeros(Ny,Nx,r);

for i=1:r
    Ru = randn(Ny,Nx);
    Rv = randn(Ny,Nx);

    % simple smoothing via repeated convolution (cheap, no toolboxes)
    Ru = smooth2d(Ru, 6);
    Rv = smooth2d(Rv, 6);

    % zero-mean and normalize stacked energy
    Ru = Ru - mean(Ru,'all');
    Rv = Rv - mean(Rv,'all');
    nrm = sqrt(sum(Ru(:).^2) + sum(Rv(:).^2)) + eps;
    PhiU(:,:,i) = Ru / nrm;
    PhiV(:,:,i) = Rv / nrm;
end

A = exp(-dt/ell);
q = sig^2*(1-exp(-2*dt/ell));

alpha = zeros(r,T);
alpha(:,1) = sig*randn(r,1);
for k=2:T
    alpha(:,k) = A*alpha(:,k-1) + sqrt(q)*randn(r,1);
end

Uhist = zeros(Ny,Nx,T);
Vhist = zeros(Ny,Nx,T);
for k=1:T
    Uk = zeros(Ny,Nx);
    Vk = zeros(Ny,Nx);
    for i=1:r
        Uk = Uk + PhiU(:,:,i)*alpha(i,k);
        Vk = Vk + PhiV(:,:,i)*alpha(i,k);
    end
    temp_U = Uk;
    temp_V = Vk;
%%%%%%%%%%%%%%%%%%%%%%%
 curPower = mean(temp_U(:).^2 + temp_V(:).^2);
 targetPower = 2;   
 scale = sqrt(targetPower / (curPower + eps));
 Uhist(:,:,k) = temp_U * scale;
 Vhist(:,:,k) =  temp_V * scale;
%%%%%%%%%%%%%%%%%%%%%%%%
end
end
