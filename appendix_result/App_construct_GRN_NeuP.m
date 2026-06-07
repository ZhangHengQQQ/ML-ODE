% This code is used to construct GRN from real data on the NeuP cell type.
%%
clear
addpath('../function')
addpath('../function/fda/')
addpath('../function/tensor_toolbox/')
record_log(mfilename)
diary on;
%% load data
cell_type = 'NeuP';
file_name = ['../real_data/data/RNA_ATAC_',cell_type, '_real_data.mat'];
load(file_name)
time_series_data = RNA_ATAC_data_time;
time = double(time);
times =  2 * (time - min(time)) / (max(time) - min(time)) - 1;
%% parameter
num_basis = [4, 4];
obj_num_basis = 3;
lambda = 0.1;
disp([num_basis, obj_num_basis, lambda])
max_iter = 2000;
sub_max_iter = 1;basis_type = "legendre"; % fourier or legendre
[num_samples, num_nodes, ~, num_omics] = size(time_series_data);
num_dim = prod(num_basis);
str = num2str([num_basis, obj_num_basis]); str = str(~isspace(str));
%%
X = eval_representation(time_series_data, basis_type, num_basis, times);
D = diff_mat(obj_num_basis, basis_type);
fidx = @(i) (i-1)*num_dim+1:i*num_dim;
%% construct GRN
%% initial B and B_ij
% initial B
B = initial_B(X, num_basis, obj_num_basis, num_nodes, fidx);
% initial B_ij
[~, B_ij] = initial_B_ij(X, B, D, lambda, obj_num_basis, num_dim, num_nodes, fidx);
%% Slove
kkt_B = zeros(1, max_iter);
fval = zeros(1, max_iter);
err_B_ij = zeros(1, max_iter);
err_B = zeros(1, max_iter);
kkt_B_ij = zeros(num_nodes, max_iter);
AUC = [];
for iter = 1:max_iter
    %% update B
    old_B_ij = B_ij;
    old_B = B;
    [B, kkt_B(iter)] = update_B(X, B, D, B_ij, obj_num_basis, num_nodes, num_dim, fidx);
    %% update B_ij
    fval_j = zeros(1,num_nodes);
    parfor obj_idx = 1:num_nodes
        [~, fval_j(obj_idx), B_ij{obj_idx}, kkt_B_ij(obj_idx, iter)] = update_B_j(X, lambda, obj_idx,...
            obj_num_basis, num_nodes, num_dim, B_ij{obj_idx}, B, D, fidx, sub_max_iter);
    end
    fval(iter) = sum(fval_j);
    err_B_ij(iter) = norm(cell2mat(B_ij)-cell2mat(old_B_ij), 'fro');
    err_B(iter) = norm(old_B' * old_B - B' * B, 'fro');
    if iter>1
        xdf = abs(fval(iter)-fval(iter-1))/fval(iter);
        fprintf(['#num_nodes = %d; iter = %d; obj = %0.4f; obj^{t+1}-obj^t=%0.4f; ' ...
            'KKT viol of B = %0.4f; KKT viol of B_ij = %0.4f; ' ...
            'B_ij^{t+1}-B_ij^t = %0.4f; B^{t+1}-B^t = %0.4f\n'], ...
            num_nodes, iter, fval(iter), xdf, ...
            kkt_B(iter), mean(kkt_B_ij(:, iter)), err_B_ij(iter), err_B(iter));
        if err_B_ij(iter)<0.0001 || xdf< 0.0001
            break
        end
    end
    % if mod(iter, 100)==0
    %     RNet = zeros(1,num_nodes);
    %     for obj_idx = 1:num_nodes
    %         idx = 1:num_nodes; idx(obj_idx) = [];
    %         for i = 1:num_nodes-1
    %             RNet(obj_idx, idx(i)) = norm(B_ij{obj_idx}(:,fidx(i)), 'fro');
    %         end
    %     end
    %     [ACC, F1, FPR, TPR, AUC_temp] = real_data_performance(RNet, cell_type);
    %     disp(AUC_temp)
    %     AUC = [AUC; cell2mat(AUC_temp)];
    % end

end
RNet = zeros(1,num_nodes);
for obj_idx = 1:num_nodes
    idx = 1:num_nodes; idx(obj_idx) = [];
    for i = 1:num_nodes-1
        RNet(obj_idx, idx(i)) = norm(B_ij{obj_idx}(:,fidx(i)), 'fro');
    end
end
[ACC, F1, FPR, TPR, AUC_temp] = real_data_performance(RNet, cell_type);
disp(AUC_temp)
% AUC = [AUC; cell2mat(AUC_temp)];
% save_path = sprintf('real_data/result/max_iter10real_data_result_nodes_%d_samples_%d_lambda_%0.1f_num_basis_%s_basis_type_%s_sub_max_iter%d.mat',...
%     num_nodes, num_samples, lambda, str, basis_type, sub_max_iter);
% save(save_path)
save_path = ['../real_data/result/RNA_ATAC_',cell_type, '_real_data_result_graph.mat'];
save(save_path)
diary off;