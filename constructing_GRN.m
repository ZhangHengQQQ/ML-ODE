% This code is used to construct GRN from real data.
%%
clear
addpath('function')
%% load data
num_basis = [3, 3, 3];
obj_num_basis = 3; 
str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));

file_name = 'real_data/data/RNA_ATAC_Prot_HSC_real_data.mat';
load(file_name)
time_series_data = RNA_ATAC_data_time;
% time_series_data(:, 5, :, :) = [];
% ex_node = [1,4,8,10,17,22,30,35,36,58,61,63];
% time_series_data(:, ex_node, :, :) = [];
[num_samples, num_nodes, ~, num_omics] = size(time_series_data); 

num_dim = prod(num_basis); 
times = [2, 3, 4, 7]; 
times = (times - min(times))/(max(times) - min(times));

basis = cell(1,num_omics);
for i = 1:num_omics
    % basis{i} = create_fourier_basis([0,1], num_basis(i));
    basis{i} = create_basis(num_basis(i), times);
end

X = zeros(num_samples, num_dim * num_nodes);
fidx = @(i) (i-1)*num_dim+1:i*num_dim;
for node_idx = 1:num_nodes
    data_node = squeeze(time_series_data(:, node_idx, :, :));
    out_prod1 = ones(1, num_samples);
    for omics_idx = 1:num_omics
        out_prod2 = ones(prod(num_basis(1:omics_idx)), num_samples);
        % fun_data = data2fd(times', data_node(:, :, omics_idx)', basis{omics_idx});
        % coefficient = getcoef(fun_data);
        coefficient = d2f(data_node(:, :, omics_idx)', basis{omics_idx});
        for sample_idx = 1:num_samples
            out_prod2(:, sample_idx) = kron(out_prod1(:, sample_idx), coefficient(:, sample_idx));
        end
        out_prod1 = out_prod2;
    end
    X(:, fidx(node_idx)) = out_prod1';
end

%% Solving
lambda = 0.2;
RR = ones(num_nodes);
parfor obj_idx = 1:num_nodes
    disp(obj_idx)
    [RR(obj_idx, :), ~, ~, B_solution]...
        = generateN(X, lambda, obj_idx, obj_num_basis, num_nodes, num_dim, fidx);
end
save("constructing_graph_result.mat")
%%

function [RNet, fval, B_obj, B] = generateN(X, lambda, obj_idx, obj_num_basis, num_nodes, num_dim, fidx)
% load generate_data\T.mat
% D = Diff_Mat(obj_num_basis);
D = Diff_Mat_L(obj_num_basis);
% D = T' * D * T;
DD = D' * D;
%% Initialization
% Initialization B
B = zeros(obj_num_basis, num_dim * (num_nodes - 1));
for i = 1:num_nodes-1
    rng(0)
    B(:,fidx(i)) = randn(obj_num_basis, num_dim);
end
% Initialization B_obj
rng(0)
[B_obj, ~] = qr(randn(obj_num_basis, num_dim)', 'econ');
B_obj = B_obj';
X_obj = X(:, fidx(obj_idx))';
X(:, fidx(obj_idx)) = [];
dim = size(X_obj, 1);
XX = X_obj * X_obj';
alpha = eigs(XX, 1);
rXX = XX - alpha * eye(dim);
%
maxiter = 10000;
maxite1 = 5000;
maxite2 = 5000;
fval = zeros(maxiter,1);

%% Solving B and B_obj
for ite = 1:maxiter
    %% -----------------------objective function values
    r_val = 0;
    for i = 1:num_nodes - 1
        r_val = r_val + norm(B(:,fidx(i)), 'fro');
    end
    C1 = B * X';
    fval(ite) = 0.5 * norm(D * B_obj * X_obj - C1, 'fro')^2 + lambda * r_val;
    %% -----------------------------------------------
    XCD = X_obj * C1' * D;
    old_fval = inf;
    for ci = 1:maxite1
        [U, ~, V] = svd(0.5 * XCD - 0.5 * rXX * B_obj' * DD, "econ");
        B_obj = V * U';
        fval1 = trace(0.5 * B_obj * (XX) * B_obj' * DD - B_obj * XCD);
        if abs((old_fval - fval1)/fval1) <= 0.001
            break
        end
        old_fval = fval1;
        % fval1
    end
    %% ---------------------------------------------
    Cval = fval(ite);
    Q = 1; gamma = 0.85; rhols = 1e-6;
    step = 0.0001; % Initial step size
    G_B = (B * X' - D * B_obj * X_obj) * X; % gradient
    nls = 0;
    for ite2 = 1:maxite2
        old_B = B;
        old_G_B = G_B;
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
        G_B = (B * X' - D * B_obj * X_obj) * X;
        % BB-step size
        y_k_1 = G_B - old_G_B;
        s_k_1 = B - old_B;
        if norm(s_k_1, 'fro')<0.001
            break
        end
        step = abs(trace(s_k_1 * y_k_1')) / trace(y_k_1 * y_k_1');
        step = max([0.0001, min([step, 10])]);
        % update line search parameters
        Qp = Q; Q = gamma*Qp + 1; Cval = (gamma*Qp*Cval + fval_temp)/Q;
        % obj_fun_val(B, X, D, B_obj, X_obj, lambda, num_nodes-1, fidx)
    end
    %% --------------------- Check for convergence
    if ite > 1 && mod(ite,10) == 0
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
%%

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

function DA = Diff_Mat_L(num_basis)
D = zeros(num_basis);
for i=1:num_basis-1
    D(i, i+1) = i;
end
syms x;
coe_mat = zeros(num_basis);
for d = 1:num_basis
    P{d} = legendreP(d-1, x);
    coe = double(coeffs(P{d}, x, 'All'));
    coe_mat(1:d, d) = flipud(coe');
end
DA = coe_mat \ D * coe_mat;
end

function B_new = proxB(B_new, mu, num_nodes, obj_num_basis, num_dim, fidx)
for i = 1:num_nodes
    if norm(B_new(:,fidx(i)), 'fro') > mu
        B_new(:,fidx(i)) = (1 - mu / norm(B_new(:,fidx(i)), 'fro')) * B_new(:, fidx(i));
    else
        B_new(:,fidx(i)) = zeros(obj_num_basis, num_dim);
    end
end
end

%%
function [accuracy, precision, recall, f1_score, tpr, fpr] = perfromance(Label, RNet)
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
%%
function data = create_basis(num_basis, x)
x_values = x * 2 - 1;
data = zeros(length(x), num_basis);
for l = 1:num_basis
    % legendreP(n,X)
    data(:, l) = legendreP(l-1, x_values);
end
end
function coe = d2f(y, basis)
coe = basis \ y;
end
