function y = dq_phi(x, p)
% DQPHI  Dual quaternion duality map Phi_p(x)_i = |x_i|^(p-2) * x_i.
%
% For 1 < p < Inf.  Using |x_i|^(p-2) = rs_i^(p-2) + eps*(p-2)*rs_i^(p-3)*m_i
% (dual real power), the map acts componentwise:
%   st part:  rs^(p-2) .* xst
%   I  part:  rs^(p-2) .* xI + (p-2)*rs^(p-3).*m .* xst
% p = 2 gives the identity.  Zero standard components contribute zero
% (their modulus is the dual zero).

rs = dq_qmod(x.st1, x.st2);
mvec = (real(conj(x.st1) .* x.I1) + real(x.st2 .* conj(x.I2))) ./ max(rs, realmin);
mvec(rs == 0) = 0;
if p == 2
    y = x;
    return;
end
rs0 = rs;  rs0(rs0 == 0) = 1;        % avoid 0^negative; contributions vanish
cs = rs0 .^ (p - 2);                 % standard part of |x_i|^(p-2)
ci = (p - 2) * rs0 .^ (p - 3) .* mvec;   % dual part of |x_i|^(p-2)
zz = (rs == 0);
ci(zz) = 0;
y = struct('st1', cs .* x.st1, 'st2', cs .* x.st2, ...
    'I1', cs .* x.I1 + ci .* x.st1, 'I2', cs .* x.I2 + ci .* x.st2);
y.st1(zz) = 0; y.st2(zz) = 0;
y.I1(zz) = 0;  y.I2(zz) = 0;
end
