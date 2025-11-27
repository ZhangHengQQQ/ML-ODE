%%
% This script is used to explore the effect of sample size on model performance
%%
clear
addpath('function/')
%% Set the necessary parameters
samples_set = 100:100:2000; % Set the number of samples to vary from 100 to 2000 in steps of 100.
noise = 0.1; % Noise coefficient $\xi$
num_samples = 20000; % Number of samples
num_basis = [3, 5]; % Number of basis functions for each modal
num_nodes_set = [10, 20, 30]; % Set the number of variables to 10, 20, 30
edge_density = 0.1; % The sparsity of the network, i.e., number of edges/num_nodes^2
obj_num_basis = 3; % Number of common space basis functions
basis_type = "legendre"; % fourier or legendre


%%
for node_idx = 1:length(num_nodes_set)
    num_nodes = num_nodes_set(node_idx);
    %% load data
    str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
    load_path = sprintf("simulation_data/synth_myzh_nodes_%d_samples_%d_density_%0.1f_noise_%s_num_basis_%s_basis_type_%s.mat",...
        num_nodes, num_samples, edge_density,num2str(noise),str, basis_type);
    load(load_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
    %% 
    for ci = 1:5
        [accuracy(sam_idx, :, ci), precision(sam_idx, :, ci), recall(sam_idx, :, ci), f1_score(sam_idx, :, ci), ...
            TPR(sam_idx, :, ci), FPR(sam_idx, :, ci), auc_val(sam_idx, :, ci)]...
            = samples_for(time_series_data, times, S, B, num_basis, obj_num_basis, basis_type, samples_set, ci);
    end
    disp('--------------------------------------------------')
    
    file_name = sprintf('synth_myzh_nodes_%d_samples_%d_density_%0.1f_noise_%s_num_basis_%s_all_samples_onelambda_duoci_10.26.mat',...
        num_nodes, num_samples, edge_density,num2str(noise),str);
    % Save the results to folder 'result'.
    save(['result/', file_name])
end
%%
function [accuracy, precision, recall, f1_score, TPR, FPR, auc]...
    = samples_for(time_series_data, times, S, B, num_basis, obj_num_basis, basis_type, samples_set, ci)
    addpath('function/')
num_nodes = size(time_series_data, 2);
num_omics = size(time_series_data, 4);
num_samples = size(time_series_data, 1);
num_dim = prod(num_basis);

% Creating a basis
basis = cell(1,num_omics);
for i = 1:num_omics
    basis{i} = create_basis(num_basis(i), basis_type, times);
end

% Calculate the representation of the data under this set of basis
% X = zeros(num_samples, num_dim * num_nodes);
% fidx = @(i) (i-1)*num_dim+1:i*num_dim;
% for node_idx = 1:num_nodes
%     data_node = squeeze(time_series_data(:, node_idx, :, :));
%     out_prod1 = ones(1, num_samples);
%     for omics_idx = 1:num_omics
%         out_prod2 = ones(prod(num_basis(1:omics_idx)), num_samples);
%         fun_data = data2fd(times', data_node(:, :, omics_idx)', basis{omics_idx});
%         coefficient = getcoef(fun_data);
%         for sample_idx = 1:num_samples
%             out_prod2(:, sample_idx) = kron(out_prod1(:, sample_idx), coefficient(:, sample_idx));
%         end
%         out_prod1 = out_prod2;
%     end
%     X(:, fidx(node_idx)) = out_prod1';
% end
X = eval_representation(time_series_data, basis, basis_type, num_basis, times)
%% label
Label = double(logical(S));

for sam_idx = 1:length(samples_set)
    disp(sam_idx)
    num_sam = samples_set(sam_idx);
    %% Solving
    lambda = 0.1;
    RR = ones(num_nodes);
    for obj_idx = 1:num_nodes
        [RR(obj_idx, :), ~, ~, ~]...
            = generateN(X(1:num_sam, :), lambda, obj_idx, obj_num_basis, num_nodes, num_dim, fidx, B, ci);
    end
    [accuracy, precision, recall, f1_score, TPR, FPR, auc] = perfromance(Label, RR);
end



end
%%
function [RNet, fval, B_obj, B] = generateN(X, lambda, obj_idx, obj_num_basis, num_nodes, num_dim, fidx, B_obj, ci)
% load generate_data\T.mat
D = Diff_Mat(obj_num_basis);
DM = diff_mat(obj_num_basis, basis_type)
% D = T' * D * T;
% DD = D' * D;
%% Initialization
% Initialization B
B = zeros(obj_num_basis, num_dim * (num_nodes - 1));
for i = 1:num_nodes-1
    rng(i+ci)
    B(:,fidx(i)) = randn(obj_num_basis, num_dim);
end
% Initialization B_obj
% [B_obj, ~] = qr(randn(obj_num_basis, num_M)', 'econ');
% B_obj = B_obj';
X_obj = X(:, fidx(obj_idx))';
X(:, fidx(obj_idx)) = [];
% dim = size(X_obj, 1);
XX = X_obj * X_obj';
% alpha = eigs(XX, 1);
% rXX = XX - alpha * eye(dim);
%
maxiter = 1000000;
fval = zeros(maxiter,1);
% Line search
Cval = obj_fun_val(B, X, D, B_obj, X_obj, lambda, num_nodes-1, fidx);
Q = 1; gamma = 0.85; rhols = 1e-6;
step = 0.0001; % Initial step size
G_B = (B * X' - D * B_obj * X_obj) * X;
%% Solve B
for ite = 1:maxiter
    %% -----------------------objective function values
    r_val = 0;
    for i = 1:num_nodes - 1
        r_val = r_val + norm(B(:,fidx(i)), 'fro');
    end
    C1 = B * X';
    fval(ite) = 0.5 * norm(D * B_obj * X_obj - C1, 'fro')^2 + lambda * r_val;

    %% -----------------------------------------------
    % obj_fun_val(B, X, D, B_obj, lambda, obj_idx, num_nodes, fidx)
    old_B = B;
    old_G_B = G_B;
    nls = 0;
    while 1 % line search
        B = old_B - step * G_B;
        B = proxB(B, step*lambda, num_nodes-1, obj_num_basis, num_dim, fidx);
        fval_temp = obj_fun_val(B, X, D, B_obj, X_obj, lambda, num_nodes-1, fidx);
        if fval_temp <= Cval + rhols * 0.5 * step * norm(G_B, 'fro')^2 ||  nls >= 5
            break
        end
        step = 0.5 * step;
        nls = nls + 1;
    end
    G_B = (B * X' - D * B_obj * X_obj) * X; % gradient
    % BB-step size
    y_k_1 = G_B - old_G_B;
    s_k_1 = B - old_B;
    step = abs(trace(s_k_1 * y_k_1')) / trace(y_k_1 * y_k_1');
    step = max([0.0001, min([step, 10])]);
    % update line search parameters
    Qp = Q; Q = gamma*Qp + 1; Cval = (gamma*Qp*Cval + fval_temp)/Q;

    %% --------------------- Check for convergence
    if ite >1
        fprintf("obj: %d, %diter, fval: %f, Relative error:%f\n", obj_idx, ite, fval(ite), (fval(ite-1) - fval(ite))/fval(ite))
    end
    if ite > 1 && abs(fval(ite) - fval(ite-1))/fval(ite)<0.00001
        break
    end

end

idx = 1:num_nodes; idx(obj_idx) = [];
RNet_temp = zeros(1,num_nodes-1);
for i = 1:num_nodes-1
    RNet_temp(i) = norm(B(:,fidx(i)), 'fro');
end
RNet = zeros(1,num_nodes);
RNet(idx) = RNet_temp;


end


function fval = obj_fun_val(B, X, D, B_obj, X_obj, lambda, num_nodes, fidx)
r_val = 0;
for i = 1:num_nodes
    r_val = r_val + norm(B(:,fidx(i)), 'fro');
end
C1 = B * X';
fval = 0.5 * norm(D * B_obj * X_obj - C1, 'fro')^2 + lambda * r_val;

end
%%
function DM = Diff_Mat(num_basis)
DM = zeros(num_basis);
submat = [0, -1; 1, 0];
for i = 1:(num_basis - 1)/2
    DM(2*i : 2*i+1, 2*i : 2*i+1) = i * submat;
end
end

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
function [accuracy, precision, recall, f1_score, tpr, fpr, auc] = perfromance(Label, RNet)
idx = eye(size(Label));
Label = Label(:); RNet = abs(RNet(:)); idx = logical(idx(:));
Label(idx) = []; RNet(idx) = [];

thr = 0:0.01:30;
accuracy = zeros(1,length(thr)); precision = zeros(1,length(thr));
recall = zeros(1,length(thr)); f1_score = zeros(1,length(thr));
tpr = zeros(1,length(thr)); fpr = zeros(1,length(thr));
for i = 1:length(thr)
    Rr = RNet;
    Rr(Rr<thr(i)) = 0;
    [a, p, r, f, tp, fp] = classification_result(Label, Rr);
    accuracy(i) = a; precision(i) = p; recall(i) = r; f1_score(i) = f;
    tpr(i) = tp; fpr(i) = fp;
    if norm(Rr)==0
        score = Rr;
    else
        score = Rr/max(max(Rr));
    end
    [~,~,~, auc(i)] = perfcurve(Label,score,1);
end
end

%%
function [accuracy, precision, recall, f1_score, TPR, FPR] = classification_result(true_labels, predicted_scores)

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
TPR = TP / (TP + FN);
FPR = FP / (TN + FP);
end
