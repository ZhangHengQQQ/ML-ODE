% This code is used to verify the convergence of Algorithm 1.
%%
clear
addpath('../function/')
addpath('../function/fda/')
addpath('../function/tensor_toolbox/')

%% Set the parameters
noise = 0.1; % Noise coefficient $\xi$
num_samples = 1000; % Number of samples
num_basis = [3, 4, 5]; % Set the number of basis functions for each modality to 5 7, respectively.
num_nodes = 10; % Set the number of variables to 10, 20, 30
edge_density = 0.1;
obj_num_basis = 3; % Number of common space basis functions
basis_type = "legendre"; % fourier or legendre
lambda = 0.1;
max_iter = 500;
%%
ci = 1;
str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));

load_path = sprintf("simulation_data/synth_data_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s_repet_%d.mat",...
    num_nodes, num_samples, edge_density, noise, str, basis_type, ci);
if isfile(load_path)
    load(load_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
else
    generate_simulation_data(num_basis, num_samples, num_nodes, edge_density, obj_num_basis, noise, basis_type, ci)
    load(load_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
end
[kkt_B, kkt_B_ij, fval, err_B_ij, err_B] = convergence_result(time_series_data, times, num_basis, obj_num_basis, basis_type, lambda, max_iter);

save_path = sprintf('simulation_result/synth_convergence_result_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s.mat',...
    num_nodes, num_samples, edge_density, noise, str, basis_type);
% Save the results to folder 'result'.
save(save_path)
fprintf("\nThe result has been saved to %s.\n", save_path)

%%
function [kkt_B, kkt_B_ij, fval, err_B_ij, err_B]...
    = convergence_result(time_series_data, times, num_basis, obj_num_basis, basis_type, lambda, max_iter)
num_nodes = size(time_series_data, 2);
num_dim = prod(num_basis);
X = eval_representation(time_series_data, basis_type, num_basis, times);
D = diff_mat(obj_num_basis, basis_type);
fidx = @(i) (i-1)*num_dim+1:i*num_dim;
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
for iter = 1:max_iter
    %% update B
    old_B_ij = B_ij;
    old_B = B;
    [B, kkt_B(iter)] = update_B(X, B, D, B_ij, obj_num_basis, num_nodes, num_dim, fidx);
    %% update B_ij
    fval_j = zeros(1,num_nodes);
    for obj_idx = 1:num_nodes
        [~, fval_j(obj_idx), B_ij{obj_idx}, kkt_B_ij(obj_idx, iter)] = update_B_j(X, lambda, obj_idx,...
            obj_num_basis, num_nodes, num_dim, B_ij{obj_idx}, B, D, fidx, 10);
    end
    fval(iter) = sum(fval_j);
    err_B_ij(iter) = norm(cell2mat(B_ij)-cell2mat(old_B_ij), 'fro');
    err_B(iter) = norm(old_B' * old_B - B' * B, 'fro');
    fprintf(['#nodes = %d; iter = %d; obj = %0.4f; KKT viol of B = %0.4f; KKT viol of B_ij = %0.4f; ' ...
        'B_ij^{t+1}-B_ij^t = %0.4f; B^{t+1}-B^t = %0.4f\n'], ...
        num_nodes, iter, fval(iter), kkt_B(iter), mean(kkt_B_ij(:,iter)), err_B_ij(iter), err_B(iter));

end
end

