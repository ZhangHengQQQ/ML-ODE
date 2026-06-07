% This code is used to construct GRN from real data on the MasP cell type using single modality.
%%
clear
addpath('../function')
addpath('../function/fda/')
addpath('../function/tensor_toolbox/')
% record_log(mfilename)
% diary on;
%% load data
cell_type = 'MasP';
file_name = ['../real_data/data/RNA_ATAC_',cell_type, '_real_data.mat'];
load(file_name)
time_series_data = RNA_ATAC_data_time;
time = double(time);
times =  2 * (time - min(time)) / (max(time) - min(time)) - 1;
%% parameter
num_basis = [3, 3];
lambda = [0.1,0.001];
max_iter = 2000;
basis_type = "legendre"; % fourier or legendre
[num_samples, num_nodes, ~, num_omics] = size(time_series_data);
str = num2str(num_basis); str = str(~isspace(str));
lambda_str = num2str(lambda); lambda_str = lambda_str(~isspace(lambda_str));
ACC = cell(1,2); F1 = cell(1,2); FPR = cell(1,2); TPR = cell(1,2); 
AUC = cell(1,2); RNet = cell(1,2); 
for m_idx =1:2
    [ACC{m_idx}, F1{m_idx}, FPR{m_idx}, TPR{m_idx}, AUC{m_idx}, RNet{m_idx}] ... 
    = construct(time_series_data(:,:,:,m_idx), times, num_basis(m_idx), ...
    basis_type, lambda(m_idx), max_iter, cell_type);
end
disp(AUC{1})
disp(AUC{2})
% save_path = sprintf(['real_data/result/real_data_singleM_result_nodes_%d_' ...
%     'samples_%d_lambda_%s_num_basis_%s_basis_type_%s.mat'],...
%     num_nodes, num_samples, lambda, str, basis_type);
% save(save_path)
save_path = ['../real_data/result/RNA_ATAC_',cell_type,'_real_data_singleM_result.mat'];
save(save_path)
function [ACC, F1, FPR, TPR, AUC, RNet] = construct(time_series_data_single, ...
    times, num_basis, basis_type, lambda, max_iter, cell_type)
%%
[~, num_nodes, ~] = size(time_series_data_single);
num_dim = num_basis;
obj_num_basis = num_basis;
X = eval_representation(time_series_data_single, basis_type, num_basis, times);
D = diff_mat(num_basis, basis_type);
fidx = @(i) (i-1)*num_dim+1:i*num_dim;
B = eye(num_basis);
%% construct GRN
%% initial B_ij
init_B_ij = cell(1,num_nodes);
for j = 1:num_nodes
    B_ij = zeros(obj_num_basis, num_dim * (num_nodes - 1));
    for i = 1:num_nodes-1
        rng(j+i, 'twister')
        B_ij(:,fidx(i)) = randn(obj_num_basis, num_dim);
    end
    init_B_ij{j} = B_ij;
end
B_ij = init_B_ij;
parfor obj_idx = 1:num_nodes
    fprintf('.')
    [~, B_ij{obj_idx}]...
        = generateN_single(X, lambda, obj_idx, obj_num_basis, ...
        num_nodes, num_dim, init_B_ij{obj_idx}, B, D, fidx, max_iter);
end
fprintf('\n')
RNet = zeros(1,num_nodes);
for obj_idx = 1:num_nodes
    idx = 1:num_nodes; idx(obj_idx) = [];
    for i = 1:num_nodes-1
        RNet(obj_idx, idx(i)) = norm(B_ij{obj_idx}(:,fidx(i)), 'fro');
    end
end
[ACC, F1, FPR, TPR, AUC] = real_data_performance(RNet, cell_type);

end
%%
function [fval, B_ij] = generateN_single(X, lambda, obj_idx, ...
    obj_num_basis, num_nodes, num_dim, B_ij, B, D, fidx, max_iter)
X_obj = X(:, fidx(obj_idx))';
X(:, fidx(obj_idx)) = [];
L = norm(X, 2);
fval = zeros(max_iter,1);
% Line search
DBX_obj = D * B * X_obj;
Cval = obj_fun_val(B_ij, X, DBX_obj, lambda, num_nodes-1, fidx);
Q = 1; gamma = 0.85; rhols = 1e-6;
step = 2/L; % Initial step size
G_B = (B_ij * X' - DBX_obj) * X;
%% Solve B
fval_temp = Cval;
for ite = 1:max_iter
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
        if fval_temp <= Cval + rhols * 0.5 * step * norm(G_B, 'fro')^2 ||  nls >= 20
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
    step = max([0.0001, min([step, L])]);
    % update line search parameters
    Qp = Q; Q = gamma*Qp + 1; Cval = (gamma*Qp*Cval + fval_temp)/Q;

    %% --------------------- Check for convergence
    if ite >1
        fprintf("obj: %d, iter: %d, fval: %f, Relative error:%f\n", obj_idx, ...
            ite, fval(ite), abs(fval(ite-1) - fval(ite))/fval(ite))
    end
    if ite > 1 && abs(fval(ite) - fval(ite-1))/fval(ite)<0.001
        break
    end

end
end

%%
function fval = obj_fun_val(B, X, DBX_obj, lambda, num_nodes, fidx)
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




