function L = laplacian(n)
%LAPLACIAN  Discrete Laplacian matrix for a string with n masses.
%   L is the n x n matrix with diagonal 2 and off-diagonal -1, i.e. the
%   negative of the discrete Laplacian sign convention used in the assignment
%   (so that K = (Tf/dx)*L is positive definite).
%
%   L = laplacian(n) returns the matrix; usage:
%       L = laplacian(3)

assert(n >= 1 && n == fix(n), 'n must be a positive integer.');
L = 2*eye(n) - diag(ones(n-1,1),1) - diag(ones(n-1,1),-1);
end
