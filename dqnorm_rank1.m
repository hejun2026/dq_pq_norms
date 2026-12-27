function [nst, nI] = dqnorm_rank1(u, v, p, q)
% DQNORM_RANK1  Exact induced p->q norm of a dual quaternion rank-one matrix.
%
% [nst, nI] = DQNORM_RANK1(u, v, p, q) returns ||u v^*||_{p->q}
%   = ||u||_q * ||v||_{p*}
% (dual real product; Theorem 12, dual quaternion version of
% Truong-Duong Lemma 2).  Here p* = p/(p-1).

ps = p / (p - 1);
[ust, uI] = dq_vnorm(u, q);
[vst, vI] = dq_vnorm(v, ps);
nst = ust * vst;
nI  = ust * vI + uI * vst;
end
