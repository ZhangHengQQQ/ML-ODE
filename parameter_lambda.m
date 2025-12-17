%%
% This script is used to verify the effect of the value of the parameter $\lambda$ on the performance of the model.
clear
addpath('function')
addpath('function/fda/')
addpath('function/tensor_toolbox/')
%% Set the necessary parameters
lambda_set = [0.00001,0.0001,0.001,0.01,0.1,1,10,100,1000, 10000]; % Setting the candidate set for lambda
noise = 0.1; % Noise coefficient $\xi$
num_samples = 500; % Number of samples
num_basis = [3, 5]; % Number of basis functions for each modal
num_nodes_set = [10, 20, 30]; % Set the number of variables to 10, 20, 30
edge_density = 0.1; % The sparsity of the network, i.e., number of edges/num_nodes^2
obj_num_basis = 3; % Number of common space basis functions
basis_type = "legendre"; % fourier or legendre
%%
num_ci = 5;
str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
%%
% Set the parameters
for node_idx = 1:length(num_nodes_set)
    num_nodes = num_nodes_set(node_idx);
    %%
    AUC = cell(1, num_ci);
    ACC = cell(1,num_ci);
    F1 = cell(1,num_ci);
    FPR = cell(1,num_ci);
    TPR = cell(1,num_ci);
    for ci =1:5
        %% load data
        load_path = sprintf("simulation_data/synth_data_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s_repet_%d.mat",...
            num_nodes, num_samples, edge_density, noise, str, basis_type, ci);
        if isfile(load_path)
            load(load_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
        else
            generate_simulation_data(num_basis, num_samples, num_nodes, edge_density, obj_num_basis, noise, basis_type, ci)
            load(load_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
        end
        fprintf('----------------------Number of nodes is %d. Repeat for the %d-th time ----------------------\n', num_nodes, ci)
        [ACC{ci}, F1{ci}, FPR{ci}, TPR{ci}, AUC{ci}] = lambda_for(time_series_data, times, S, B, num_basis, obj_num_basis, basis_type, lambda_set, ci);
    end
    save_path = sprintf('simulation_result/synth_lambda_result_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s.mat',...
        num_nodes, num_samples, edge_density, noise, str, basis_type);
    % Save the results to folder 'result'.
    save(save_path)
    fprintf("\nThe result has been saved to %s.\n", save_path)

end
%%
function [ACC, F1, FPR, TPR, AUC] ...
    = lambda_for(time_series_data, times, S, B, num_basis, obj_num_basis, basis_type, lambda_set, ci)
addpath('function/')
num_nodes = size(time_series_data, 2);
num_dim = prod(num_basis);
X = eval_representation(time_series_data, basis_type, num_basis, times);
D = diff_mat(obj_num_basis, basis_type);
fidx = @(i) (i-1)*num_dim+1:i*num_dim;
% label
Label = double(logical(S));
AUC = zeros(1,length(lambda_set));
ACC = cell(1,length(lambda_set));
F1 = cell(1,length(lambda_set));
FPR = cell(1,length(lambda_set));
TPR = cell(1,length(lambda_set));
for lambda_idx = 1:length(lambda_set)
    lambda = lambda_set(lambda_idx);
    %% Solving
    estimatedN = ones(num_nodes);
    % Initialize B
    init_B_ij = cell(1,num_nodes);
    for j = 1:num_nodes
        B_ij = zeros(obj_num_basis, num_dim * (num_nodes - 1));
        for i = 1:num_nodes-1
            rng(j+i+ci+1, 'twister')
            B_ij(:,fidx(i)) = randn(obj_num_basis, num_dim);
        end
        init_B_ij{j} = B_ij;
    end
    fprintf('Current lambda: %f, number of nodes: %d. Estimating...', lambda, num_nodes);
    for obj_idx = 1:num_nodes
        [estimatedN(obj_idx, :), ~, ~]...
            = generateN(X, lambda, obj_idx, obj_num_basis, ...
            num_nodes, num_dim, init_B_ij{obj_idx}, B, D, fidx);
        fprintf('.');
    end
    [ACC{lambda_idx}, F1{lambda_idx}, FPR{lambda_idx}, TPR{lambda_idx}, AUC(lambda_idx)] =...
        performance(Label, estimatedN);
    fprintf('\n')
end

end
