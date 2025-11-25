%%
% This script is used to generate simulation data.
%%
clear
addpath('fdaM/')
rng(1)
%%  Adjustable parameters
num_M = 2; % Number of modalities
num_basis = [3, 3]; % Number of basis functions for each modal
num_samples = 100; % Number of samples
num_nodes = 10; % Number of variables (or genes)
edge_density = 0.5; % The sparsity of the network, i.e., number of edges/num_nodes^2
obj_num_basis = 5; % Number of common space basis functions
noise = 0; % Noise coefficient $\xi$
basis_type = "fourier"; % Type of basis functions: fourier or legendre
%% Generating a simulation network
str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
num_dim = prod(num_basis);
i = 0;
while 1
    rng(i+1)
    S = full(sprand(num_nodes, num_nodes, edge_density));
    S = S .* (ones(num_nodes) - eye(num_nodes));
    if sum(sum(S) == 0) == 0 && sum(sum(S, 2) == 0) == 0
        % Prevent any row from being all zeros
        break
    end
end 
S = double(logical(S));
% Initialization B_ij
[row_idx, col_idx] = find(S);
B_ij = cell(num_nodes);
for i = 1:length(row_idx)
    if row_idx(i) ~= col_idx(i)
        rng(i)
        B_ij{row_idx(i), col_idx(i)} = randn(obj_num_basis, num_dim);
    end  
end
% Initialization B
rng(1)
tt = randn(num_dim, obj_num_basis);
B = orth(tt)';
D = Diff_Mat(obj_num_basis, basis_type);

%% Generate maltimodal data according to simulation networks
% 'Display','iter',
myfun = @(X) fun(X, B, B_ij, D, num_M, num_basis, num_nodes, obj_num_basis);
options = optimoptions('fsolve', 'Algorithm', 'levenberg-marquardt', 'Display', 'none');
parfor i = 1:num_samples
    rng(i)
    X = rand(sum(num_basis) * num_nodes, 1)*100-50;
    [X_solution(:, i), fval] = fsolve(myfun, X, options);
    fprintf('Generate sample %d; the value of the objective function %f \n', i, norm(fval,'fro'));
end

%%
X = zeros(num_samples, num_dim * num_nodes);
fidx = @(i) (i-1)*num_dim+1:i*num_dim;
len = sum(num_basis);
for k = 1:num_samples
    X_s = reshape(X_solution(:, k), [len, num_nodes]);
    outpro1 = ones(1,num_nodes);
    for i = 1:num_M
        outpro2 = zeros(prod(num_basis(1:i)), num_nodes);
        for j = 1:num_nodes
            outpro2(:, j) = kron(outpro1(:, j ), X_s(1:num_basis(i), j));
        end
        outpro1 = outpro2;
        X_s(1:num_basis(i), :) = [];
    end
    X_p = outpro2;
    % The first dimension represents the sample index
    X(k, :) = X_p(:)'; 
end

%% Creating a basis
if basis_type == "fourier"
    times = linspace(0, 1, 50);
elseif basis_type == "legendre"
    times = linspace(-1, 1, 50);
end
num_times = length(times);
basis = cell(num_M, 1);
for i = 1:num_M
    if basis_type == "fourier"
        basis{i} = create_fourier_basis([0,1], num_basis(i));
    elseif basis_type == "legendre" 
        leg_basis = zeros(num_times, num_basis(i));
        for j = 1:num_basis(i)
            leg_basis(:,j) = sqrt((2*(j-1)+1)/2)*legendreP(j-1, times);
        end
        basis{i} = leg_basis;
    end
end
len = sum(num_basis);
X_s = reshape(X_solution, [len, num_nodes, num_samples]);
data_nodes = cell(1,num_nodes);
% Stores time series data, four dimensions (sample, node, moment, modal)
time_series_data = zeros(num_samples, num_nodes, num_times, num_M);

for i = 1:num_nodes
    corr_node = squeeze(X_s(:,i,:)); 
    for j = 1:num_M
        if basis_type == "fourier"
            fun_data = fd(corr_node(1:num_basis(j), :), basis{j}); 
            time_series_data(:, i, :, j) = eval_fd(times, fun_data)' + noise * randn(num_samples, num_times);
        elseif basis_type =="legendre"
            time_series_data(:, i, :, j) = corr_node(1:num_basis(j), :)' * basis{j}' + noise * randn(num_samples, num_times);
        end
            corr_node(1:num_basis(j), :) = []; 
    end
end
%% print information
% fprintf("生成模拟数据已完成。数据信息如下：\n节点个数为：%d\n样本个数为：%d\n网络稀疏程度为: %0.1f\n 噪声比例为:%s\n基函数的个数为:%s\n基函数类型为：%s.mat",...
%     num_nodes, num_samples, edge_density,num2str(noise),str, basis_type);

fprintf("\nSimulation data generation completed. Data information as follows:\n" + ...
    "Number of nodes: %d\nNumber of samples: %d\nNumber of modalities:%d\nNetwork sparsity: %0.1f\n" + ...
    "Noise ratio: %s\nNumber of basis functions: %s\nBasis function type: %s\n", ...
    num_nodes, num_samples, num_M, edge_density, num2str(noise), str, basis_type);

%% Save the generated data
save_path = sprintf("simulation_data/synth_myzh_nodes_%d_samples_%d_density_%0.1f_noise_%s_num_basis_%s_basis_type_%s.mat",...
    num_nodes, num_samples, edge_density,num2str(noise),str, basis_type);
save(save_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
fprintf("\nThe generated data has been saved to %s.", save_path)


%% objective funtion
function f = fun(X, B_object, B, D, num_M, num_basis, num_nodes, n)
len = sum(num_basis);
X_s = reshape(X, [len, num_nodes]);
outpro1 = ones(1,num_nodes);
for i = 1:num_M
    outpro2 = zeros(prod(num_basis(1:i)), num_nodes);
    for j = 1:num_nodes
        outpro2(:, j) = kron(outpro1(:, j ), X_s(1:num_basis(i), j));
    end
    outpro1 = outpro2;
    X_s(1:num_basis(i), :) = [];
end
X_p = outpro2;
sumD = zeros(n, num_nodes);
D_B_o = zeros(n, num_nodes);
for i = 1:num_nodes
    for j = 1:num_nodes
        if ~isempty(B{i,j}) && j ~= i
            sumD(:,i) = sumD(:,i) + B{i, j} * X_p(:, j);
        end
    end
    D_B_o(:,i) = D * B_object * X_p(:, i);
end
f = D_B_o - sumD;
end


%%  
function DM = Diff_Mat(num_basis, basis_type)
% Derive the matrix representation of the differential operator according to the type of basis functions
% num_basis: number of basis functions
% basis_type: type of basis functions
if basis_type == "fourier"
    if mod(num_basis, 2)==2
        error("When using a Fourier-type basis, the number of basis functions must be odd.")
    end
    sigma = zeros(num_basis, 1);
    for k = 2:num_basis
        if mod(k, 2) == 0
            sigma(k) = 4 * pi^2 * (k/2)^2;
        else
            sigma(k) = 4 * pi^2 * ((k-1)/2)^2;
        end
    end
    L = diag(sqrt(1+sigma));
    submat = [0, 2*pi; -2*pi, 0];
    D_bar = zeros(num_basis);
    for i = 1:(num_basis - 1)/2
        D_bar(2*i : 2*i+1, 2*i : 2*i+1) = i * submat;
    end
    DM = D_bar/L;
elseif basis_type == "legendre"
    k = 0:num_basis-1;
    G0 = sqrt((2*k+1)'*(2*k+1))/2;
    G1 = diag(2./(2*k+1));
    G2 = zeros(num_basis);
    for i = 1:num_basis
        ki = i-1;
        for j = 1:num_basis
            kj = j-1;
            if mod(ki+kj, 2) == 0
                G2(i,j) = min([ki,kj]) * (min([ki,kj])+1);
            else
                G2(i,j) = 0;
            end
        end
    end
    G = G0 .* (G1 + G2);
    L = chol(G);
    D_bar = zeros(num_basis);
    for i = 1:num_basis
        ki = i-1;
        for j = 1:num_basis
            kj = j-1;
            if kj <= ki-1 && mod(kj,2)==mod(ki-1,2)
                D_bar(i,j) = sqrt((2*ki+1)*(2*kj+1));
            else
                D_bar(i,j) = 0;
            end
        end
    end
    DM = D_bar/L;
end
end


