function y = dq_divreal(x, a, b)
% DQDIVREAL  Divide dual quaternion vector by a dual real a + eps*b.
%
% 1/(a + eps*b) = 1/a - eps*b/a^2  (a ~= 0), so
%   y.st = x.st/a,   y.I = x.I/a - (b/a^2)*x.st.

y = struct('st1', x.st1 / a, 'st2', x.st2 / a, ...
    'I1', x.I1 / a - (b / a^2) * x.st1, ...
    'I2', x.I2 / a - (b / a^2) * x.st2);
end
