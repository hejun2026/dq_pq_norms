function B = dq_adj(A)
% DQADJ  Dual quaternion conjugate transpose B = A^*.
%
% For a quaternion matrix Q = Q1 + Q2*j (Q1, Q2 complex), the quaternion
% conjugate transpose is Q^H = Q1' - Q2.'*j, i.e. (Q^H)1 = Q1',
% (Q^H)2 = -Q2.'.  The dual quaternion conjugate transpose acts
% componentwise: (Ast + eps*AI)^* = Ast^H + eps*AI^H.

B = struct('st1', A.st1', 'st2', -A.st2.', ...
    'I1', A.I1', 'I2', -A.I2.');
end
