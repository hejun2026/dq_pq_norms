function C = dq_mm(A, B)
% DQ_MM  Dual quaternion matrix-matrix product C = A*B.
%
% C = DQ_MM(A, B) computes the product of dual quaternion matrices
% A = Ast + eps*AI and B = Bst + eps*BI:
%   (AB)st = Ast * Bst
%   (AB)I  = Ast * BI + AI * Bst
%
% In the complex representation (Q = Q1 + Q2*j), the quaternion matrix
% product follows the rule:
%   (AB)1 = A1*B1 - A2*conj(B2)
%   (AB)2 = A1*B2 + A2*conj(B1)
% and the infinitesimal part follows the same pattern layer by layer.

Cst1 = A.st1 * B.st1 - A.st2 * conj(B.st2);
Cst2 = A.st1 * B.st2 + A.st2 * conj(B.st1);
CI1  = A.st1 * B.I1 - A.st2 * conj(B.I2) + A.I1 * B.st1 - A.I2 * conj(B.st2);
CI2  = A.st1 * B.I2 + A.st2 * conj(B.I1) + A.I1 * B.st2 + A.I2 * conj(B.st1);
C = struct('st1', Cst1, 'st2', Cst2, 'I1', CI1, 'I2', CI2);
end
