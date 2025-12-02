% This code is used to verify the convergence of Algorithm 1.
%%
clear
addpath('function/')
addpath('function/fdaM/')
addpath('function/tensor_toolbox/')

%% Set the parameters
noise = 0.1; % Noise coefficient $\xi$
num_samples = 500; % Number of samples
num_basis = [3, 5]; % Set the number of basis functions for each modality to 5 7, respectively.
num_nodes_set = [10]; % Set the number of variables to 10, 20, 30
edge_density = 0.1;

obj_num_basis = 3; % Number of common space basis functions
basis_type = "legendre"; % fourier or legendre
lambda = 0.1;
%%
ci = 1;
str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
for node_idx = 1:length(num_nodes_set)
    num_nodes = num_nodes_set(node_idx);
    load_path = sprintf("simulation_data/synth_data_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s_repet_%d.mat",...
        num_nodes, num_samples, edge_density, noise, str, basis_type, ci);
    if isfile(load_path)
        load(load_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
    else
        generate_simulation_data(num_basis, num_samples, num_nodes, edge_density, obj_num_basis, noise, basis_type, ci)
        load(load_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
    end
    [kkt_B, fval, err_B_ij] = convergence_result(time_series_data, times, num_basis, obj_num_basis, basis_type, lambda);
    figure
    plot(kkt_B)
    ylim([0,max(kkt_B)])
    figure
    plot(fval)
    ylim([0,max(fval)])
    figure
    plot(err_B_ij)
    ylim([0,max(err_B_ij)])



end
%%
function [kkt_B, fval, err_B_ij]...
    = convergence_result(time_series_data, times, num_basis, obj_num_basis, basis_type, lambda)
num_nodes = size(time_series_data, 2);
num_dim = prod(num_basis);
X = eval_representation(time_series_data, basis_type, num_basis, times);
D = diff_mat(obj_num_basis, basis_type);
fidx = @(i) (i-1)*num_dim+1:i*num_dim;
%% initial B and B_ij
% initial B
B = initial_B(X, num_basis, obj_num_basis, num_nodes, fidx);
[~, B_ij] = initial_B_ij(X, B, D, lambda, obj_num_basis, num_dim, num_nodes, fidx);
%% Slove
max_iter = 500;
kkt_B = zeros(1, max_iter);
fval = zeros(1, max_iter);
err_B_ij = zeros(1, max_iter);
for iter = 1:max_iter
    disp(iter)
    %% 更新B
    old_B_ij = B_ij;
    [B, kkt_B(iter)] = update_B(X, B, D, B_ij, obj_num_basis, num_nodes, num_dim, fidx);
    %% 更新B_ij
    fval_j = zeros(1,num_nodes);
    for obj_idx = 1:num_nodes
        [~, fval_j(obj_idx), B_ij{obj_idx}] = update_B_j(X, lambda, obj_idx,...
            obj_num_basis, num_nodes, num_dim, B_ij{obj_idx}, B, D, fidx);
    end
    fval(iter) = sum(fval_j);
    err_B_ij(iter) = norm(cell2mat(B_ij)-cell2mat(old_B_ij), 'fro');
end
end
