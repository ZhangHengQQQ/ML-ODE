%%
% This script is used to explore the effect of modality number on model performance
%%
clear
addpath('function/')
record_log(mfilename)
diary on;
%% Set the necessary parameters
samples_set = 50:50:30000; % Set the number of samples to vary from 100 to 2000 in steps of 100.
noise = 0.1; % Noise coefficient $\xi$
num_samples = 30000; % Number of samples
% num_basis_set = {[3, 3],[3, 3, 3],[3, 3, 3, 3],[3, 3, 3, 3, 3],[3, 3, 3, 3, 3, 3]}; % Number of basis functions for each modal
num_basis_set = {[3, 3, 3, 3, 3],[3, 3, 3, 3, 3, 3]}; % Number of basis functions for each modal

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
            = samples_for(time_series_data, times, S, B, num_basis, obj_num_basis, basis_type, samples_set, lambda, ci);
    end
    save_path = sprintf('simulation_result/gpu_synth_modality_num_result_nodes_%d_samples_%d_density_%0.1f_noise_%0.1f_num_basis_%s_basis_type_%s.mat',...
        num_nodes, num_samples, edge_density, noise, str, basis_type);
    % Save the results to folder 'result'.
    save(save_path)
    fprintf("\nThe result has been saved to %s.\n", save_path)
end
diary off;
%%
function [ACC, F1, FPR, TPR, AUC]...
    = samples_for(time_series_data, times, S, B, num_basis, obj_num_basis, basis_type, samples_set, lambda, ci)
addpath('function/')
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
gX_num_set = cell(1, length(samples_set));
for sam_idx = 1:length(samples_set)
    num_sam = samples_set(sam_idx);
    gX_num_set{sam_idx} = gpuArray(X(1:num_sam, :));
end
gB    = gpuArray(B);
gD    = gpuArray(D);
gLabel = gpuArray(Label);
glambda = gpuArray(lambda);

for sam_idx = 1:length(samples_set)
    num_sam = samples_set(sam_idx);
    %% Solving
    estimatedN = ones(num_nodes, 'gpuArray');

    % Initialize B
    init_B_ij = cell(1,num_nodes);
    for j = 1:num_nodes
        B_ij = zeros(obj_num_basis, num_dim * (num_nodes - 1));
        for i = 1:num_nodes-1
            rng(j+i+ci+1, 'twister')
            B_ij(:,fidx(i)) = randn(obj_num_basis, num_dim);
        end
        init_B_ij{j} = gpuArray(B_ij);
    end
    fprintf('Current sample size: %d, number of nodes: %d. Estimating...', num_sam, num_nodes);
    gobj_num_basis = gpuArray(obj_num_basis);
    gnum_nodes = gpuArray(num_nodes);
    gnum_dim = gpuArray(num_dim);
    for obj_idx = 1:gnum_nodes
    
        [estimatedN(obj_idx, :), ~, ~]...
            = generateN(gX_num_set{sam_idx}, glambda, gobj_idx, gobj_num_basis, ...
            gnum_nodes, gnum_dim, init_B_ij{obj_idx}, gB, gD, fidx);
        fprintf('.');
    end
    [ACC{sam_idx}, F1{sam_idx}, FPR{sam_idx}, TPR{sam_idx}, AUC(sam_idx)] =...
        performance(gLabel, estimatedN);
    fprintf('\n')
end
end
