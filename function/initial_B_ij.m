function [fval, B_ij_hat] = initial_B_ij(X, B_0, D, lambda, obj_num_basis, num_dim, num_nodes, fidx)

init_B_ij = cell(1,num_nodes);
for j = 1:num_nodes
    B_ij = zeros(obj_num_basis, num_dim * (num_nodes - 1));
    for i = 1:num_nodes-1
        rng(j+i, 'twister')
        B_ij(:,fidx(i)) = randn(obj_num_basis, num_dim);
    end
    init_B_ij{j} = B_ij;
end
B_ij_hat = cell(1, num_nodes);
fval = cell(1, num_nodes);
for obj_idx = 1:num_nodes
    [~, fval{obj_idx}, B_ij_hat{obj_idx}]...
        = generateN(X, lambda, obj_idx, obj_num_basis, ...
        num_nodes, num_dim, init_B_ij{obj_idx}, B_0, D, fidx);
end
end
