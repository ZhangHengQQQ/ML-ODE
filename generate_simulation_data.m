%%
% This script is used to generate simulation data.
% This code only demonstrates the case where the basis function types of the observation space and the common space are identical, 
% i.e., both using Fourier basis functions or both using Legendre polynomial basis functions.
%%
function generate_simulation_data(num_M, num_basis, num_samples, num_nodes, edge_density, obj_num_basis, noise, basis_type)
%%  Parameter Description and Default Values
% num_M = 2; % Number of modalities
% num_basis = [3, 3]; % Number of basis functions for each modal
% num_samples = 100; % Number of samples
% num_nodes = 10; % Number of variables (or genes)
% edge_density = 0.5; % The sparsity of the network, i.e., number of edges/num_nodes^2
% obj_num_basis = 5; % Number of common space basis functions
% noise = 0; % Noise coefficient $\xi$
% basis_type = "fourier"; % Type of basis functions: fourier or legendre
%% Parameter Format Validation
arguments
    num_M            (1,1) double {mustBeInteger,mustBePositive}              = 2
    num_basis        (1,:) double {mustBeInteger,mustBePositive}              = [3, 3]
    num_samples      (1,1) double {mustBeInteger,mustBePositive}              = 100
    num_nodes        (1,1) double {mustBeInteger,mustBePositive}              = 10
    edge_density     (1,1) double {mustBeGreaterThanOrEqual(edge_density,0),...
                                    mustBeLessThanOrEqual(edge_density,1)}    = 0.3
    obj_num_basis    (1,1) double {mustBeInteger,mustBePositive}              = 3
    noise            (1,1) double {mustBeNonnegative}                         = 0.1
    basis_type       (1,:) char {mustBeMember(basis_type,{'fourier','legendre'})} = 'fourier'
end
if strcmp(basis_type, 'fourier')
    if any(mod(num_basis, 2) == 0)
        error('When basis_type = "fourier", all elements of num_basis must be odd. Current num_basis = [%s].', ...
              strjoin(string(num_basis), ', '));
    end
    if mod(obj_num_basis, 2) == 0
        error('When basis_type = "fourier", obj_num_basis must be odd. Current obj_num_basis = %d.', obj_num_basis);
    end
end
if num_M ~= length(num_basis)
    error('The length of num_basis should be equal to num_M');
end
%%
addpath('fdaM/')
%% Generating a simulation network
str = num2str([num_basis,obj_num_basis]); str = str(~isspace(str));
num_dim = prod(num_basis);
% i = 0;
% while 1
%     rng(i+1)
%     S = full(sprand(num_nodes, num_nodes, edge_density));
%     S = S .* (ones(num_nodes) - eye(num_nodes));
%     if sum(sum(S) == 0) == 0 && sum(sum(S, 2) == 0) == 0
%         % Prevent any row from being all zeros
%         break
%     end
% end 
% while 1
%     rng(i+1)
%     S = full(sprand(num_nodes, num_nodes, edge_density));
%     S = S .* (ones(num_nodes) - eye(num_nodes));
%     if all(sum(S, 2) ~= 0)
%         % Prevent any row from being all zeros
%         break
%     end
% end 
S = zeros(num_nodes, num_nodes);
for i = 1:num_nodes
    rng(i+1)
    T = full(sprand(1, num_nodes-1, edge_density));
    S(i, :) = [T(1:i-1), 0, T(i:end)];
end
S = S .* (ones(num_nodes) - eye(num_nodes));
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
D = diff_mat(obj_num_basis, basis_type);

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
% fidx = @(i) (i-1)*num_dim+1:i*num_dim;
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
if strcmp(basis_type, 'fourier')
    times = linspace(0, 1, 50);
elseif strcmp(basis_type, 'legendre')
    times = linspace(-1, 1, 50);
end
num_times = length(times);
basis = cell(num_M, 1);
for i = 1:num_M
    if strcmp(basis_type, 'fourier')
        basis{i} = create_fourier_basis([0,1], num_basis(i));
    elseif strcmp(basis_type, 'legendre')
        leg_basis = zeros(num_times, num_basis(i));
        for j = 1:num_basis(i)
            leg_basis(:,j) = sqrt((2*(j-1)+1)/2)*legendreP(j-1, times);
        end
        basis{i} = leg_basis;
    end
end
len = sum(num_basis);
X_s = reshape(X_solution, [len, num_nodes, num_samples]);
% data_nodes = cell(1,num_nodes);
% Stores time series data, four dimensions (sample, node, moment, modal)
time_series_data = zeros(num_samples, num_nodes, num_times, num_M);

for i = 1:num_nodes
    corr_node = squeeze(X_s(:,i,:)); 
    for j = 1:num_M
        if strcmp(basis_type, 'fourier')
            fun_data = fd(corr_node(1:num_basis(j), :), basis{j}); 
            rng(i*num_M + j)
            time_series_data(:, i, :, j) = eval_fd(times, fun_data)' + noise * randn(num_samples, num_times);
        elseif strcmp(basis_type, 'legendre')
            rng(i*num_M + j)
            time_series_data(:, i, :, j) = corr_node(1:num_basis(j), :)' * basis{j}' + noise * randn(num_samples, num_times);
        end
            corr_node(1:num_basis(j), :) = []; 
    end
end
%% print information
fprintf("\nSimulation data generation completed. Data information as follows:\n" + ...
    "Number of nodes: %d\nNumber of samples: %d\nNumber of modalities:%d\nNetwork sparsity: %0.1f\n" + ...
    "Noise ratio: %s\nNumber of basis functions: %s\nBasis function type: %s\n", ...
    num_nodes, num_samples, num_M, edge_density, num2str(noise), str, basis_type);

%% Save the generated data
save_path = sprintf("simulation_data/synth_myzh_nodes_%d_samples_%d_density_%0.1f_noise_%s_num_basis_%s_basis_type_%s.mat",...
    num_nodes, num_samples, edge_density,num2str(noise),str, basis_type);
save(save_path, "X_solution", "B_ij", "B", "time_series_data", "S", "D", "X", "times", "basis_type")
fprintf("\nThe generated data has been saved to %s.\n", save_path)
end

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

