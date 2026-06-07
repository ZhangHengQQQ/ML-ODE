% This code is used to initialize B
function B_0 = initial_B(X, num_basis, obj_num_basis, num_nodes, fidx)
all_X = cell(num_nodes, 1);
for i =1:num_nodes
    all_X{i} = X(:,fidx(i));
end
X = cell2mat(all_X);
mean_X = mean(X);
C = permute( reshape(mean_X(:), flip(num_basis)), flip(1:length(num_basis)));
tC = tensor(C);
T = tucker_als(tC, obj_num_basis);
TU = T.u;
B_0=zeros(obj_num_basis, prod(num_basis));
for j=1:obj_num_basis
    temp = 1;
    for i = 1:length(TU)
        temp = kron(temp, TU{i}(:,j)');
    end
    B_0(j, :) = temp;
end
end