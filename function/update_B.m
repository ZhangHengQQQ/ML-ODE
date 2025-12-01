%%
function [RNet, fval, B] = update_B(X, B, D, B_ij, obj_num_basis, num_nodes, num_dim, fidx)

DD = D' * D;
XX = zeros(num_dim);
% XC = cell(1,num_nodes);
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
M = XC * D+T * B' * DD;


X_obj = X(:, fidx(obj_idx))';
X(:, fidx(obj_idx)) = [];
dim = size(X_obj, 1);
XX = X_obj * X_obj';

rXX = XX - alpha * eye(dim);
%

r_val = 0;
for i = 1:num_nodes - 1
    r_val = r_val + norm(B(:,fidx(i)), 'fro');
end
C1 = B * X';
fval(ite) = 0.5 * norm(D * B_obj * X_obj - C1, 'fro')^2 + lambda * r_val;
%% -----------------------------------------------
XCD = X_obj * C1' * D;
old_fval = inf;
for ci = 1:maxite1
    [U, ~, V] = svd(0.5 * XCD - 0.5 * rXX * B_obj' * DD, "econ");
    B_obj = V * U';
    fval1 = trace(0.5 * B_obj * (XX) * B_obj' * DD - B_obj * XCD);
    if abs((old_fval - fval1)/fval1) <= 0.001
        break
    end
    old_fval = fval1;
    % fval1
end
end