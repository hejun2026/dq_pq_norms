function A = dq_outer(u, v)
% DQOUTER  Dual quaternion rank-one matrix A = u * v^*.
%
% For quaternion columns u = u1 + u2*j, v = v1 + v2*j the product
% u v^H has complex blocks (derived from the componentwise rule
% (q r)1 = q1 r1 - q2 conj(r2), (q r)2 = q1 r2 + q2 conj(r1)):
%   (u v^H)1 =  u1*v1' + u2*v2'
%   (u v^H)2 = -u1*v2.' + u2*v1.'
% The dual part is (u v^*)I = ust vI^* + uI vst^*.

n = length(u.st1);
zv = zeros(n, 1);
ust = struct('st1', u.st1, 'st2', u.st2, 'I1', zv, 'I2', zv);
uI  = struct('st1', u.I1,  'st2', u.I2,  'I1', zv, 'I2', zv);
vst = struct('st1', v.st1, 'st2', v.st2, 'I1', zv, 'I2', zv);
vI  = struct('st1', v.I1,  'st2', v.I2,  'I1', zv, 'I2', zv);
P = qout(ust, vst);
Q1 = qout(ust, vI);
Q2 = qout(uI, vst);
A = struct('st1', P.s1, 'st2', P.s2, 'I1', Q1.s1 + Q2.s1, 'I2', Q1.s2 + Q2.s2);
end

function W = qout(a, b)
% Quaternion outer product a*b^H for zero-infinitesimal structs.
W.s1 = a.st1 * b.st1' + a.st2 * b.st2';
W.s2 = -a.st1 * b.st2.' + a.st2 * b.st1.';
end
