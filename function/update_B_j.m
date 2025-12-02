%%
function [RNet, fval_temp, B_ij] = update_B_j(X, lambda, obj_idx, obj_num_basis, num_nodes, num_dim, B_ij, B, D, fidx)
X_obj = X(:, fidx(obj_idx))';
X(:, fidx(obj_idx)) = [];
L = norm(X, 2)^2;
DBX_obj = D * B * X_obj;
Cval = obj_fun_val(B_ij, X, DBX_obj, lambda, num_nodes-1, fidx);
step = 2/L; % Initial step size
G_B = (B_ij * X' - DBX_obj) * X;
%% Solve B
%% -----------------------------------------------
old_B = B_ij;
nls = 0;
while 1 % line search
    B_ij = old_B - step * G_B;
    B_ij = proxB(B_ij, step*lambda, num_nodes-1, obj_num_basis, num_dim, fidx);
    fval_temp = obj_fun_val(B_ij, X, DBX_obj, lambda, num_nodes-1, fidx);
    % if fval_temp <= Cval + rhols * 0.5 * step * norm(G_B, 'fro')^2 ||  nls >= 5
    %     break
    % end
    if fval_temp <= Cval ||  nls >= 1000
        break
    end
    step = 0.5 * step;
    nls = nls + 1;
end
fprintf('寻找次数%d', nls)
idx = 1:num_nodes; idx(obj_idx) = [];
RNet = zeros(1,num_nodes);
for i = 1:num_nodes-1
    RNet(idx(i)) = norm(B_ij(:,fidx(i)), 'fro');
end
end

%%
function fval = obj_fun_val(B, X, DBX_obj, lambda, num_nodes, fidx)
% num_samples = size(X,1);
r_val = 0;
for i = 1:num_nodes
    r_val = r_val + norm(B(:,fidx(i)), 'fro');
end
C1 = B * X';
fval = 0.5 * norm(DBX_obj - C1, 'fro')^2 + lambda * r_val;
end
%%
function B_new = proxB(B_new, mu, num_nodes, obj_num_basis, num_M, fidx)
for i = 1:num_nodes
    if norm(B_new(:,fidx(i)), 'fro') > mu
        B_new(:,fidx(i)) = (1 - mu / norm(B_new(:,fidx(i)), 'fro')) * B_new(:, fidx(i));
    else
        B_new(:,fidx(i)) = zeros(obj_num_basis, num_M);
    end
end
end


