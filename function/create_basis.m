% create_basis - Generate a specified number and type of basis functions
%
% Syntax:
%   basis = create_basis(num_basis, basis_type, times)
%
% Input Parameters:
%   num_basis    - The number of basis functions (positive integer)
%                  This parameter defines how many basis functions will be generated.
%
%   basis_type   - The type of the basis functions (string)
%                  Specifies the type of basis functions to generate. It can be:
%                    - 'fourier'  - Generate Fourier basis functions
%                    - 'legendre' - Generate Legendre basis functions
%
%   times        - The vector of time points (array)
%                  A vector containing the time points used to calculate the basis functions.
%                  This is typically a vector on the interval [0, 1].
%
% Output Parameters:
%   basis        - The generated basis functions
%                  If 'fourier' is chosen, it returns a Fourier basis matrix;
%                  If 'legendre' is chosen, it returns a matrix of Legendre polynomials.
%
function basis = create_basis(num_basis, basis_type, times)
addpath('function/fdaM/')
if strcmp(basis_type, 'fourier')
    basis = create_fourier_basis([0,1], num_basis);
elseif strcmp(basis_type, 'legendre')
    num_times = length(times);
    basis = zeros(num_times, num_basis);
    for j = 1:num_basis
        basis(:,j) = sqrt((2*(j-1)+1)/2)*legendreP(j-1, times);
    end
end
end