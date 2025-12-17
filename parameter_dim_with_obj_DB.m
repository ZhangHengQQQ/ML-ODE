% This code is used to explore the effect of basis number on model performance.
clear
addpath('function')
addpath('function/fda/')
addpath('function/tensor_toolbox/')
record_log(mfilename)
diary on;
%% Set the necessary parameters
noise = 0.1; % Set of the noise parameters $\xi$.
num_samples = 500; % Number of samples
% num_basis_set = 1:6; % Number of basis functions for each modal
num_nodes_set = [10,20,30]; % Set the number of variables to 10, 20, 30
edge_density = 0.1; % The sparsity of the network, i.e., number of edges/num_nodes^2
% obj_num_basis = 3; % Number of common space basis functions
basis_type = "legendre"; % fourier or legendre
lambda = 0.1;
num_basis = [8, 8];
obj_num_basis = min(num_basis);
num_basis_set={2:num_basis(1), 2:num_basis(2)};
%%
num_ci = 5;
str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
%%
for node_idx = 1:length(num_nodes_set)
    num_nodes = num_nodes_set(node_idx);
    %%
    AUC = cell(1, num_ci);
    ACC = cell(1,num_ci);
    F1 = cell(1,num_ci);
    FPR = cell(1,num_ci);
    TPR = cell(1,num_ci);
    for ci = 1:num_ci
        load_path = sprintf("simulation_data/synth_data_nodes_%d_samples_%d_" + ...
            "density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s_repet_%d.mat",...
            num_nodes, num_samples, edge_density, noise, str, basis_type, ci);
        if isfile(load_path)
            load(load_path,  "B", "time_series_data", "S", "D", "times", "basis_type")
        else
            generate_simulation_data(num_basis, num_samples, num_nodes, ...
                edge_density, obj_num_basis, noise, basis_type, ci)
            load(load_path,  "B", "time_series_data", "S", "D", "times", "basis_type")
        end
        fprintf('----------------------Number of nodes is %d. Repeat for the %d-th time ----------------------\n', num_nodes, ci)
        [ACC{ci}, F1{ci}, FPR{ci}, TPR{ci}, AUC{ci}]...
            = num_basis_for(time_series_data, times, S, B, num_nodes, ...
            num_basis_set, num_basis, basis_type, lambda, ci);
    end
    save_path = sprintf("simulation_result/synth_dim_with_obj_DB_result_nodes_%d_"+ ...
        "samples_%d_density_%0.1f_noise_%0.1f_basis_type_%s.mat",...
        num_nodes, num_samples, edge_density, noise, basis_type);
    % Save the results to folder 'result'.
    save(save_path)
    fprintf("\nThe result has been saved to %s.\n", save_path)
end
diary off;
%%
function [ACC, F1, FPR, TPR, AUC] ...
    = num_basis_for(time_series_data, times, S, B, num_nodes, num_basis_set, ...
    num_basis_orin, basis_type, lambda, ci)
addpath('function/')
AUC = zeros(length(num_basis_set{1}), length(num_basis_set{2}));
ACC = cell(length(num_basis_set{1}),  length(num_basis_set{2}));
F1 = cell(length(num_basis_set{1}),length(num_basis_set{2}));
FPR = cell(length(num_basis_set{1}), length(num_basis_set{2}));
TPR = cell(length(num_basis_set{1}), length(num_basis_set{2}));
for num_basis_set_i =1:length(num_basis_set{1})
    for num_basis_set_j = num_basis_set_i:length(num_basis_set{2})
        num_basis = [num_basis_set{1}(num_basis_set_i), num_basis_set{2}(num_basis_set_j)];
        num_dim = prod(num_basis);
        obj_num_basis = min(num_basis);
        fidx = @(i) (i-1)*num_dim+1:i*num_dim;
        D = diff_mat(obj_num_basis, basis_type);
        X = eval_representation(time_series_data, basis_type, num_basis, times);
        % label
        Label = double(logical(S));
        %% Solving
        estimatedN = ones(num_nodes);
        % Initialize B_ij
        init_B_ij = cell(1,num_nodes);
        for j = 1:num_nodes
            B_ij = zeros(obj_num_basis, num_dim * (num_nodes - 1));
            for i = 1:num_nodes-1
                rng(j+i+ci+1, 'twister')
                B_ij(:,fidx(i)) = randn(obj_num_basis, num_dim);
            end
            init_B_ij{j} = B_ij;
        end
        % process B
        process_B = zeros(obj_num_basis, num_dim);
        for i = 1:obj_num_basis
            T = reshape(B(i, :), fliplr(num_basis_orin));
            Bsub = T(1:num_basis(2), 1:num_basis(1));
            process_B(i, :) = Bsub(:)';
        end
        fprintf('Current num_basis: %d %d, obj_num_basis: %d, number of nodes: %d. Estimating', num_basis(1), num_basis(2), obj_num_basis, num_nodes);
        for obj_idx = 1:num_nodes
            [estimatedN(obj_idx, :), ~, ~]...
                = generateN(X, lambda, obj_idx, obj_num_basis, ...
                num_nodes, num_dim, init_B_ij{obj_idx}, process_B, D, fidx);
            fprintf('.');
        end
        [ACC{num_basis_set_i, num_basis_set_j}, F1{num_basis_set_i, num_basis_set_j}, ...
            FPR{num_basis_set_i, num_basis_set_j}, TPR{num_basis_set_i, num_basis_set_j}, ...
            AUC(num_basis_set_i, num_basis_set_j)] = performance(Label, estimatedN);
        fprintf('\n')
    end
end
end
