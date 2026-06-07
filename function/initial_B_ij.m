% This code is used to initialize B_ij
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

numCores = feature('numcores'); 
fprintf('Initializing B_ij')
if num_nodes > numCores
    parfor obj_idx = 1:num_nodes
        fprintf('.')
        [~, fval{obj_idx}, B_ij_hat{obj_idx}]...
            = generateN(X, lambda, obj_idx, obj_num_basis, ...
            num_nodes, num_dim, init_B_ij{obj_idx}, B_0, D, fidx);
    end
else
    for obj_idx = 1:num_nodes
        fprintf('.')
        [~, fval{obj_idx}, B_ij_hat{obj_idx}]...
            = generateN(X, lambda, obj_idx, obj_num_basis, ...
            num_nodes, num_dim, init_B_ij{obj_idx}, B_0, D, fidx);
    end
end
fprintf('\n')
end
