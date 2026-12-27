function y = dq_mv(A, x)
% DQMV  Dual quaternion matrix-vector product y = A*x.
%
% Quaternion product rule for (A1 + A2*j)*(x1 + x2*j):
%   (Ax)1 = A1*x1 - A2*conj(x2)
%   (Ax)2 = A1*x2 + A2*conj(x1)
% Dual part: Ax = Ast*xst + eps*(Ast*xI + AI*xst).

yst1 = A.st1 * x.st1 - A.st2 * conj(x.st2);
yst2 = A.st1 * x.st2 + A.st2 * conj(x.st1);
yI1  = A.st1 * x.I1 - A.st2 * conj(x.I2) + A.I1 * x.st1 - A.I2 * conj(x.st2);
yI2  = A.st1 * x.I2 + A.st2 * conj(x.I1) + A.I1 * x.st2 + A.I2 * conj(x.st1);
y = struct('st1', yst1, 'st2', yst2, 'I1', yI1, 'I2', yI2);
end
