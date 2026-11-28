function [M_mat,K_mat] = construct_2nd_order_matrices(string_params)
%CONSTRUCT_2ND_ORDER_MATRICES  Mass and stiffness matrices of the string.
%   [M_mat,K_mat] = construct_2nd_order_matrices(string_params) builds the
%   n x n mass matrix M_mat = (M/n)*I and the n x n stiffness matrix
%   K_mat = (Tf/dx)*L, where L is the discrete Laplacian matrix.
%
%   Inputs (struct fields): n, M (total mass), Tf (tension), L (length),
%   c (damping, unused here), dx (horizontal spacing = L/(n+1)).
%
%   Note: the stiffness K uses the sign convention where the discrete
%   Laplacian has +2 on the diagonal and -1 off-diagonal, consistent with
%   K = -(Tf/dx)*Q in the assignment's Eq. (23) where Q has -2/+1.

assert(isstruct(string_params), 'string_params must be a struct.');
assert(string_params.n >= 1 && string_params.n == fix(string_params.n), 'n must be a positive integer.');
assert(string_params.M > 0 && string_params.Tf > 0 && string_params.L > 0, 'Invalid string parameters.');

n = string_params.n;
if ~isfield(string_params,'dx') || isempty(string_params.dx)
    dx = string_params.L/(n+1);
else
    dx = string_params.dx;
end
assert(isscalar(dx) && isfinite(dx) && dx > 0, 'dx must be positive and finite.');

M_mat = (string_params.M / n) * eye(n);
K_mat = (string_params.Tf / dx) * laplacian(n);
end
