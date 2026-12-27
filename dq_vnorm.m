function [nst, nI, mvec] = dq_vnorm(x, p)
% DQVNORM  Dual quaternion l_p norm (rank-2 dual number).
%
% [nst, nI] = DQ_VNORM(x, p) returns ||x||_p = nst + eps*nI for the dual
% quaternion vector x and 1 <= p <= Inf, where the dual real number is
% compared lexicographically.
%
% Formula (Definition 1 of the paper): writing m_i for the dual parts of
% the component moduli |x_i| = |xst_i| + eps*m_i,
%   ||x||_p = ||xst||_p + eps * ( sum_i |xst_i|^(p-1) m_i ) / ||xst||_p^(p-1).
% For p = Inf: lexicographic max over components.

rs = dq_qmod(x.st1, x.st2);
mvec = (real(conj(x.st1) .* x.I1) + real(x.st2 .* conj(x.I2))) ./ max(rs, realmin);
mvec(rs == 0) = 0;
if isinf(p)
    nst = max(rs);
    sel = (rs >= nst * (1 - 1e-12));
    if ~any(sel), sel = (rs == nst); end
    nI = max(mvec(sel));
    return;
end
if p == 1
    nst = sum(rs);
    nI = sum(mvec);
else
    S = sum(rs .^ p);
    nst = S^(1/p);
    nI = sum(rs .^ (p-1) .* mvec) * S^(1/p - 1);
end
end
