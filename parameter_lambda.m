%%
% This script is used to verify the effect of the value of the parameter $\lambda$ on the performance of the model.
clear
addpath('function/')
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
    fprintf('Current lambda: %d, number of nodes: %d. Estimating...', lambda, num_nodes);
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

