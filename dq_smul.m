function c = dq_smul(a, b)
% DQSMUL  Product of two dual quaternion scalars.
%
% c = a*b for dual quaternion scalars a = a_st + eps*a_I,
% b = b_st + eps*b_I with quaternion parts (a1,a2), (b1,b2):
%   (q r)1 = q1 r1 - q2 conj(r2),   (q r)2 = q1 r2 + q2 conj(r1)
%   (a b)_I = a_st b_I + a_I b_st.

c1s = a.st1 * b.st1 - a.st2 * conj(b.st2);
c2s = a.st1 * b.st2 + a.st2 * conj(b.st1);
c1I = a.st1 * b.I1 - a.st2 * conj(b.I2) + a.I1 * b.st1 - a.I2 * conj(b.st2);
c2I = a.st1 * b.I2 + a.st2 * conj(b.I1) + a.I1 * b.st2 + a.I2 * conj(b.st1);
c = struct('st1', c1s, 'st2', c2s, 'I1', c1I, 'I2', c2I);
end
