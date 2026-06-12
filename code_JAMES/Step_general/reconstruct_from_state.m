function [Uhat,Vhat] = reconstruct_from_state(mk, basis)
r = size(basis.Phi_u,2);
alpha = mk(1:r);

[Ny,Nx,~] = size(basis.Phi_grid_u);
Uhat = basis.mean_u;
Vhat = basis.mean_v;

for i=1:r
    Uhat = Uhat + basis.Phi_grid_u(:,:,i) * alpha(i);
    Vhat = Vhat + basis.Phi_grid_v(:,:,i) * alpha(i);
end
end
