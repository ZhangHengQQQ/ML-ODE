% This code is used to explore the effect of modality number on model performance
%%
clear
addpath('function')
addpath('function/fda/')
addpath('function/tensor_toolbox/')
record_log(mfilename)
diary on;
%% Set the necessary parameters
samples_set = {[50:50:1000, 2000:1000:30000], [50:50:1000, 2000:1000:30000],...
    [50:50:2000, 3000:1000:30000], [50:100:5050, 6000:1000:30000],...
    [50:500:22000, 23000:1000:30000]}; % Set the number of samples to vary from 100 to 2000 in steps of 100.
noise = 0.1; % Noise coefficient $\xi$
num_samples = 30000; % Number of samples
num_basis_set = {[3, 3],[3, 3, 3],[3, 3, 3, 3],[3, 3, 3, 3, 3],[3, 3, 3, 3, 3, 3]}; % Number of basis functions for each modal
% num_basis_set = {[3, 3, 3, 3, 3],[3, 3, 3, 3, 3, 3]}; % Number of basis functions for each modal
% num_basis_set = {[3]}; % Number of basis functions for each modal

num_nodes = 10; % Set the number of variables to 10, 20, 30
edge_density = 0.1; % The sparsity of the network, i.e., number of edges/num_nodes^2
obj_num_basis = 3; % Number of common space basis functions
basis_type = "legendre"; % fourier or legendre
lambda = 0.1;
%%
num_ci = 5;
%%
for num_basis_idx = 1:length(num_basis_set)
    num_basis = num_basis_set{num_basis_idx};
    str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
    %%
    AUC = cell(1, num_ci);
    ACC = cell(1,num_ci);
    F1 = cell(1,num_ci);
    FPR = cell(1,num_ci);
    TPR = cell(1,num_ci);
    for ci = 1:num_ci
        %% load data
        load_path = sprintf("simulation_data/synth_data_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s_repet_%d.mat",...
            num_nodes, num_samples, edge_density, noise, str, basis_type, ci);
        if isfile(load_path)
            load(load_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
        else
            generate_simulation_data(num_basis, num_samples, num_nodes, edge_density, obj_num_basis, noise, basis_type, ci)
            load(load_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
        end
        fprintf('----------------------Number of modality is %d. Repeat for the %d-th time ----------------------\n', length(num_basis), ci)
        [ACC{ci}, F1{ci}, FPR{ci}, TPR{ci}, AUC{ci}]...
            = samples_for(time_series_data, times, S, B, num_basis, obj_num_basis, basis_type, samples_set{num_basis_idx}, lambda, ci);
    end
    save_path = sprintf('simulation_result/synth_modality_num_ss_result_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s.mat',...
        num_nodes, num_samples, edge_density, noise, str, basis_type);
    % Save the results to folder 'result'.
    save(save_path)
    fprintf("\nThe result has been saved to %s.\n", save_path)
end
diary off;
%%
function [ACC, F1, FPR, TPR, AUC]...
    = samples_for(time_series_data, times, S, B, num_basis, obj_num_basis, basis_type, samples_set, lambda, ci)
num_nodes = size(time_series_data, 2);
num_dim = prod(num_basis);
X = eval_representation(time_series_data, basis_type, num_basis, times);
D = diff_mat(obj_num_basis, basis_type);
fidx = @(i) (i-1)*num_dim+1:i*num_dim;
% label
Label = double(logical(S));
AUC = zeros(1,length(samples_set));
ACC = cell(1,length(samples_set));
F1 = cell(1,length(samples_set));
FPR = cell(1,length(samples_set));
TPR = cell(1,length(samples_set));
X_num_set = cell(1, length(samples_set));
for sam_idx = 1:length(samples_set)
    num_sam = samples_set(sam_idx);
    X_num_set{sam_idx} = X(1:num_sam, :);
end
for sam_idx = 1:length(samples_set)
    num_sam = samples_set(sam_idx);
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
    fprintf('Current sample size: %d, number of nodes: %d. Estimating...', num_sam, num_nodes);
    for obj_idx = 1:num_nodes
        [estimatedN(obj_idx, :), ~, ~]...
            = generateN(X_num_set{sam_idx}, lambda, obj_idx, obj_num_basis, ...
            num_nodes, num_dim, init_B_ij{obj_idx}, B, D, fidx);
        fprintf('.');
    end
    [ACC{sam_idx}, F1{sam_idx}, FPR{sam_idx}, TPR{sam_idx}, AUC(sam_idx)] =...
        performance(Label, estimatedN);
    fprintf('\n')
end
end
