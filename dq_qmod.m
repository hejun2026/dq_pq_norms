function r = dq_qmod(u1, u2)
% DQQMOD  Componentwise quaternion moduli.
%
% r = DQ_QMOD(u1, u2) returns |u_i| for the quaternion vector
% u = u1 + u2*j, i.e. r_i = sqrt(|u1_i|^2 + |u2_i|^2).

r = sqrt(abs(u1).^2 + abs(u2).^2);
end
