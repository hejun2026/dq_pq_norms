function y = dq_mulreal(x, a, b)
% DQMULREAL  Multiply dual quaternion vector by a dual real a + eps*b.
%
%   y.st = a*x.st,   y.I = a*x.I + b*x.st.

y = struct('st1', a * x.st1, 'st2', a * x.st2, ...
    'I1', a * x.I1 + b * x.st1, 'I2', a * x.I2 + b * x.st2);
end
