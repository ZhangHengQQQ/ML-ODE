% This code is used to update B_j when solving the model
function [RNet, fval_temp, B_ij, sf] = update_B_j(X, lambda, obj_idx, obj_num_basis, num_nodes, num_dim, B_ij, B, D, fidx, maxiter)

X_obj = X(:, fidx(obj_idx))';
X(:, fidx(obj_idx)) = [];
L = norm(X, 2)^2;
fval = zeros(maxiter,1);
% Line search
DBX_obj = D * B * X_obj;
Cval = obj_fun_val(B_ij, X, DBX_obj, lambda, num_nodes-1, fidx);
Q = 1; gamma = 0.85; rhols = 1e-6;
step = 2/L; % Initial step size
G_B = (B_ij * X' - DBX_obj) * X;
%% Solve B
fval_temp = Cval;
for ite = 1:maxiter
    %% -----------------------objective function values
    fval(ite) = fval_temp;
    %% -----------------------------------------------
    % obj_fun_val(B, X, D, B_obj, lambda, obj_idx, num_nodes, fidx)
    old_B = B_ij;
    old_G_B = G_B;
    nls = 0;
    while 1 % line search
        B_ij = old_B - step * G_B;
        B_ij = proxB(B_ij, step*lambda, num_nodes-1, obj_num_basis, num_dim, fidx);
        fval_temp = obj_fun_val(B_ij, X, DBX_obj, lambda, num_nodes-1, fidx);
        if fval_temp <= Cval + rhols * 0.5 * step * norm(G_B, 'fro')^2 ||  nls >= 5
            break
        end
        step = 0.5 * step;
        nls = nls + 1;
    end
    G_B = (B_ij * X' - DBX_obj) * X; % gradient
    % BB-step size
    y_k_1 = G_B - old_G_B;
    s_k_1 = B_ij - old_B;
    step = abs(trace(s_k_1 * y_k_1')) / trace(y_k_1 * y_k_1');
    step = max([0.0001, min([step, 2/L])]);
    % update line search parameters
    Qp = Q; Q = gamma*Qp + 1; Cval = (gamma*Qp*Cval + fval_temp)/Q;

    %% --------------------- Check for convergence
    % if ite >1
    %     fprintf("obj: %d, iter: %d, fval: %f, Relative error:%f\n", obj_idx, ite, fval(ite), (fval(ite-1) - fval(ite))/fval(ite))
    % end
    if ite > 1 && abs(fval(ite) - fval(ite-1))/fval(ite)<0.000001
        break
    end

end


idx = 1:num_nodes; idx(obj_idx) = [];
RNet = zeros(1,num_nodes);
sf = 0;
for i = 1:num_nodes-1
    RNet(idx(i)) = norm(B_ij(:,fidx(i)), 'fro');
    sf = sf+ isSubgradFroNorm(B_ij(:,fidx(i)), G_B(:, fidx(i)), lambda);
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
%%
function tf = isSubgradFroNorm(B, G, lambda)
tol = 1e-8;
nrmX = norm(B, 'fro');
if nrmX > tol
    target = lambda*B / nrmX;  
    diffMat = -G - target; 
    tf = norm(diffMat, 'fro');
else
    tf = double(~(norm(G, 'fro') <= 1 + tol));
end
end

