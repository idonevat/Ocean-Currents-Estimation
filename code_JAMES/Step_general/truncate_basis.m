function b2 = truncate_basis(basis, r)
b2 = basis;
b2.Phi_u = basis.Phi_u(:,1:r);
b2.Phi_v = basis.Phi_v(:,1:r);
b2.Phi_grid_u = basis.Phi_grid_u(:,:,1:r);
b2.Phi_grid_v = basis.Phi_grid_v(:,:,1:r);
b2.lambda = basis.lambda(1:r);
b2.info = basis.info;
b2.info.r_max = r;
end
