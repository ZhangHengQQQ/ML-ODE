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
basis_type = "legendre"; % Type of basis functions: fourier or legendre
% basis_type = "fourier"; % Type of basis functions: fourier or legendre
disp(noise)
%% Generating a simulation network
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
times = linspace(0, 1, 50);
num_times = length(times);
basis = cell(num_M, 1);
for i = 1:num_M
    if basis_type == "fourier"
        basis{i} = create_fourier_basis([0,1], num_basis(i));
    elseif basis_type == "legendre" 
        basis{i} = create_legendre_basis([0,1], num_basis(i));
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
        fun_data = fd(corr_node(1:num_basis(j), :), basis{j}); 
        time_series_data(:, i, :, j) = eval_fd(times, fun_data)' + noise * randn(num_samples, num_times);
        corr_node(1:num_basis(j), :) = []; 
    end
end
%% Save the generated data
str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
save(sprintf("simulation_data/synth_myzh_nodes_%d_samples_%d_density_%0.1f_noise_%s_num_basis_%s_basis_type_%s.mat",...
    num_nodes, num_samples, edge_density,num2str(noise),str, basis_type), ...
    "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")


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

%%
function basis_fun = create_legendre_basis(domain, num_basis)
%CREATE_LEGENDRE_BASIS  在给定区间上构造 Legendre 多项式基
%
%   basis_fun = CREATE_LEGENDRE_BASIS([a,b], N)
%   返回一个函数句柄 basis_fun，使得
%       Phi = basis_fun(x)
%   得到尺寸为 length(x) × N 的矩阵，Phi(:,k) 是第 k 个基函数。
%
%   这里使用的是区间 [a,b] 上的正交归一 Legendre 基函数。

    a = domain(1);
    b = domain(2);

    % 返回一个函数句柄，和 create_fourier_basis 的形式保持一致
    basis_fun = @(x) evaluate_legendre_basis(x, a, b, num_basis);

end

% ================== 内部计算函数 ==================
function Phi = evaluate_legendre_basis(x, a, b, N)
    % 确保 x 是列向量
    x = x(:);

    % 把区间 [a,b] 映射到 [-1,1]：t = (2x - (a+b)) / (b-a)
    t = (2 * x - (a + b)) / (b - a);

    % 预分配矩阵：每一列是一阶 Legendre 多项式
    Phi = zeros(numel(t), N);

    % P_0(t) = 1
    if N >= 1
        Phi(:, 1) = 1;
    end

    % P_1(t) = t
    if N >= 2
        Phi(:, 2) = t;
    end

    % 递推公式：
    % (n) P_n(t) = ((2n-1) t P_{n-1}(t) - (n-1) P_{n-2}(t)) / n
    % 注意这里 n 是多项式阶数，从 1 开始；第 k 列对应 P_{k-1}
    for k = 3:N
        n = k - 1;  % 多项式阶数
        Phi(:, k) = ((2*n - 1) .* t .* Phi(:, k-1) - (n - 1) .* Phi(:, k-2)) / n;
    end

    % -------- 可选：做成在 [a,b] 上的正交归一基 --------
    % 在 [-1,1] 上：
    %   ∫_{-1}^1 P_n(t)^2 dt = 2 / (2n + 1)
    % 映射到 [a,b] 后：
    %   ∫_{a}^b P_n( mapped(x) )^2 dx = (b-a) / (2n + 1)
    % 所以要归一化，系数为 sqrt( (2n+1)/(b-a) )
    n0 = 0:(N-1);                          % P_0, P_1, ..., P_{N-1}
    scale = sqrt((2*n0 + 1) / (b - a));    % 1 × N 行向量

    % 隐式扩展（R2016b+）/ 或者用 bsxfun
    Phi = Phi .* scale;                    % 每一列乘上对应归一化系数
end

