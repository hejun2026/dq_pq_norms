function y = dq_zeros(m, n)
% DQZEROS  Dual quaternion vector/matrix of zeros.
%
% Representation: a dual quaternion vector x = xst + eps*xI, where each
% part is a quaternion vector u = u1 + u2*j with complex arrays u1, u2.
% Stored as struct with fields st1, st2, I1, I2.
%
% y = DQ_ZEROS(m, n) returns the m-by-n dual quaternion zero matrix
% (n = 1 gives a vector).

if nargin < 2, n = 1; end
z = zeros(m, n);
y = struct('st1', z, 'st2', z, 'I1', z, 'I2', z);
end
