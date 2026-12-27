function y = dq_normalize(x, p)
% DQNORMALIZE  Normalize a dual quaternion vector in the l_p norm.
%
% y = x / ||x||_p using dual real division; ||y||_p = 1 + eps*0.

[nst, nI] = dq_vnorm(x, p);
y = dq_divreal(x, nst, nI);
end
