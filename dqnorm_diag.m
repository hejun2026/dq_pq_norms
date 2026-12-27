function [nst, nI] = dqnorm_diag(a, p, q)
% DQNORM_DIAG  Exact induced p->q norm of a dual quaternion diagonal matrix.
%
% [nst, nI] = DQNORM_DIAG(a, p, q) computes ||diag(a)||_{p->q} exactly for
% the dual quaternion diagonal a (struct vector with fields st1, st2, I1,
% I2, each n-by-1):
%   p <= q : ||diag(a)|| = max_i |a_i|            (lexicographic dual max)
%   p >  q : ||diag(a)|| = ( sum_i |a_i|^{pq/(p-q)} )^{(p-q)/(pq)}
% (Theorem 11; dual quaternion version of Truong-Duong Lemma 1.)
%
% Component moduli |a_i| = alpha_i + eps*mu_i are combined with dual real
% arithmetic (chain rule for dual powers).

rs = dq_qmod(a.st1, a.st2);
mu = (real(conj(a.st1) .* a.I1) + real(a.st2 .* conj(a.I2))) ./ max(rs, realmin);
mu(rs == 0) = 0;
if p <= q
    [nst, nI] = dq_maxdual(rs, mu);
else
    c = p * q / (p - q);
    e = (p - q) / (p * q);
    T_st = sum(rs .^ c);
    T_I  = c * sum(rs .^ (c - 1) .* mu);
    nst = T_st^e;
    nI  = e * T_st^(e - 1) * T_I;
end
end
