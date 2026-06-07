% This code is used to compute the representation of data under the basis functions
function X = eval_representation(time_series_data, basis_type, num_basis, times)
[num_samples, num_nodes, ~, num_M] = size(time_series_data);
num_dim = prod(num_basis);
% Creating a basis
basis = cell(1,num_M);
for i = 1:num_M
    basis{i} = create_basis(num_basis(i), basis_type, times);
end
% Calculate the representation of the data under this set of basis
X = zeros(num_samples, num_dim * num_nodes);
fidx = @(i) (i-1)*num_dim+1:i*num_dim;
for node_idx = 1:num_nodes
    data_node = squeeze(time_series_data(:, node_idx, :, :));
    out_prod1 = ones(1, num_samples);
    for omics_idx = 1:num_M
        out_prod2 = ones(prod(num_basis(1:omics_idx)), num_samples);
        if strcmp(basis_type, 'fourier')
            fun_data = data2fd(times', data_node(:, :, omics_idx)', basis{omics_idx});
            coefficient = getcoef(fun_data);
        elseif strcmp(basis_type, 'legendre')
            coefficient = basis{omics_idx}\data_node(:, :, omics_idx)';
        end
        for sample_idx = 1:num_samples
            out_prod2(:, sample_idx) = kron(out_prod1(:, sample_idx), coefficient(:, sample_idx));
        end
        out_prod1 = out_prod2;
    end
    X(:, fidx(node_idx)) = out_prod1';
end

end