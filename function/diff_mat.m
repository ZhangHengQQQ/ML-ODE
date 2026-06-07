% This code is used to compute the matrix representation of the differential operator under the basis functions
function DM = diff_mat(num_basis, basis_type)
% Derive the matrix representation of the differential operator according to the type of basis functions
% num_basis: number of basis functions
% basis_type: type of basis functions
if strcmp(basis_type, 'fourier')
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
elseif strcmp(basis_type, 'legendre')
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