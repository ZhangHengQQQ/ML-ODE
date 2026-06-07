% This code is used to update B when solving the model
function [B, kkt_B] = update_B(X, B, D, B_ij, obj_num_basis, num_nodes, num_dim, fidx)
num_samples = size(X,1);
DD = D' * D;
XX = zeros(num_dim);
XC = zeros(num_dim, obj_num_basis);
for obj_idx = 1:num_nodes
    X_obj = X(:, fidx(obj_idx))';
    X_temp = X;
    X_temp(:, fidx(obj_idx)) = [];
    XC = XC + X_obj * X_temp * B_ij{obj_idx}';
    XX = XX + X_obj * X_obj';
end
alpha = eigs(XX, 1);
T = alpha * eye(num_dim) - XX;
Z = XC * D;
M = Z + T * B' * DD;
[U, ~, V] = svd(M, "econ");
%% 计算kkt违反程度
DDBXX = DD * B *XX;
grad_B = Z' - DDBXX - symmetrize(B*(Z-DDBXX')) * B;
kkt_B = norm(grad_B, 'fro')^2/(num_samples^2);
%% 更新B
B = V * U';

end
%%
function A_sym = symmetrize(A)
A_sym = (A + A')/2;
end
