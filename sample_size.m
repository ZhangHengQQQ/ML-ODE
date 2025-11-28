%%
% This script is used to explore the effect of sample size on model performance
%%
clear
addpath('function/')
%% Set the necessary parameters
samples_set = 100:100:2000; % Set the number of samples to vary from 100 to 2000 in steps of 100.
noise = 0.1; % Noise coefficient $\xi$
num_samples = 10000; % Number of samples
num_basis = [3, 5]; % Number of basis functions for each modal
num_nodes_set = [10, 20, 30]; % Set the number of variables to 10, 20, 30
edge_density = 0.1; % The sparsity of the network, i.e., number of edges/num_nodes^2
obj_num_basis = 3; % Number of common space basis functions
basis_type = "legendre"; % fourier or legendre
lambda = 0.1;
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
        %% load data
        load_path = sprintf("simulation_data/synth_data_nodes_%d_samples_%d_density_%0.1f_noise_%s_num_basis_%s_basis_type_%s_repet_%d.mat",...
            num_nodes, num_samples, edge_density,num2str(noise), str, basis_type, ci);
        if isfile(load_path)
            load(load_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
        else
            generate_simulation_data(num_basis, num_samples, num_nodes, edge_density, obj_num_basis, noise, basis_type, ci)
            load(load_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
        end
        fprintf('节点个数为%d。重复第%d次--------------------------------------------------\n', num_nodes, ci)
        [ACC{ci}, F1{ci}, FPR{ci}, TPR{ci}, AUC{ci}]...
            = samples_for(time_series_data, times, S, B, num_basis, obj_num_basis, basis_type, samples_set, lambda, ci);
    end
    save_path = sprintf('result/synth_result_nodes_%d_samples_%d_density_%0.1f_noise_%s_num_basis_%s_basis_type_%s.mat',...
        num_nodes, num_samples, edge_density,num2str(noise), str, basis_type);
    % Save the results to folder 'result'.
    save(save_path)
    fprintf("\nThe result has been saved to %s.\n", save_path)
end
%%
function [ACC, F1, FPR, TPR, AUC]...
    = samples_for(time_series_data, times, S, B, num_basis, obj_num_basis, basis_type, samples_set, lambda, ci)
addpath('function/')
num_nodes = size(time_series_data, 2);
num_dim = prod(num_basis);
X = eval_representation(time_series_data, basis_type, num_basis, times);
D = diff_mat(obj_num_basis, basis_type);
fidx = @(i) (i-1)*num_dim+1:i*num_dim;
%% label
Label = double(logical(S));
AUC = zeros(1,length(samples_set));
ACC = cell(1,length(samples_set));
F1 = cell(1,length(samples_set));
FPR = cell(1,length(samples_set));
TPR = cell(1,length(samples_set));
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
    fprintf('当前样本个数为%d，节点数为%d。正在估计', num_sam, num_nodes);
    for obj_idx = 1:num_nodes
        [estimatedN(obj_idx, :), ~, ~]...
            = generateN(X(1:num_sam, :), lambda, obj_idx, obj_num_basis, ...
            num_nodes, num_dim, init_B_ij{obj_idx}, B, D, fidx);
        fprintf('.');
    end
    [ACC{sam_idx}, F1{sam_idx}, FPR{sam_idx}, TPR{sam_idx}, AUC(sam_idx)] =...
        perfromance(Label, estimatedN);
    fprintf('\n')
end
end
%%
function [RNet, fval, B_ij] = generateN(X, lambda, obj_idx, obj_num_basis, num_nodes, num_dim, B_ij, B, D, fidx)
% B_ij = zeros(obj_num_basis, num_dim * (num_nodes - 1));
% for i = 1:num_nodes-1
%     rng(i+1+1, 'twister')
%     B_ij(:,fidx(i)) = randn(obj_num_basis, num_dim);
% end
X_obj = X(:, fidx(obj_idx))';
X(:, fidx(obj_idx)) = [];
L = norm(X, 2);
maxiter = 10000;
fval = zeros(maxiter,1);
% Line search
DBX_obj = D * B * X_obj;
Cval = obj_fun_val(B_ij, X, DBX_obj, lambda, num_nodes-1, fidx);
Q = 1; gamma = 0.85; rhols = 1e-6;
step = 0.0001; % Initial step size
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
    step = max([0.0001, min([step, L])]);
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
for i = 1:num_nodes-1
    RNet(idx(i)) = norm(B_ij(:,fidx(i)), 'fro');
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

%%
function [ACC, F1, FPR, TPR, AUC] = perfromance(Label, RNet)
idx = eye(size(Label));
Label = Label(:); RNet = abs(RNet(:)); idx = logical(idx(:));
Label(idx) = []; RNet(idx) = [];
[FPR,TPR,T, AUC] = perfcurve(Label,RNet,1);
ACC = zeros(1,length(T)); F1 = zeros(1,length(T));
for i=1:length(T)
    Rr = RNet;
    Rr(Rr < T(i)) = 0;
    [ACC(i), F1(i)] = classification_result(Label, Rr);
end
end

%%
function [accuracy, f1_score] = classification_result(true_labels, predicted_scores)
predicted_labels = double(logical(predicted_scores));
[C, ~] = confusionmat(true_labels, predicted_labels, "Order", [1,0]);
TP = C(1,1); % True Positive
TN = C(2,2); % True Negative
FP = C(2,1); % False Positive
FN = C(1,2); % False Negative
accuracy = (TP + TN) / sum(C(:));
precision = TP / (TP + FP);
recall = TP / (TP + FN);
f1_score = 2 * (precision * recall) / (precision + recall);
end
