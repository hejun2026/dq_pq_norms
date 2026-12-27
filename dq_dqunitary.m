function U = dq_dqunitary(n, scaleS)
% DQ_DQUNITARY  Random dual quaternion unitary matrix.
%
% U = DQ_DQUNITARY(n) returns an n-by-n DQ-unitary matrix
% U = Ust + eps*UI satisfying U^* U = I in the dual quaternion algebra,
% equivalently:
%   Ust^* Ust = I           (quaternion unitary)
%   Ust^* UI + UI^* Ust = 0  (infinitesimal condition: UI = Ust * S,
%                              S anti-Hermitian)
%
% The standard part Ust is a random quaternion unitary matrix obtained
% by: (1) generating a random complex unitary Q via QR, (2) multiplying
% by a diagonal matrix of random unit quaternions to introduce
% j-components.  The infinitesimal part is UI = Ust * S where S is a
% random anti-Hermitian quaternion matrix scaled by SCALES (default 1e-2).
%
% For a quaternion matrix S = S1 + S2*j, anti-Hermitian means S^* = -S:
%   S1^* = -S1   (S1 is complex anti-Hermitian)
%   S2.' =  S2   (S2 is complex symmetric, i.e. transpose = itself)

if nargin < 2, scaleS = 1e-2; end

% --- standard part: random quaternion unitary
% Step 1: random complex unitary via QR
G = randn(n) + 1i*randn(n);
[Q, ~] = qr(G);
% Step 2: random unit quaternion phases to introduce j-components
Ust1 = zeros(n); Ust2 = zeros(n);
for i = 1:n
    % random unit quaternion: q = w + xi + yj + zk
    q = randn(4, 1); q = q / norm(q);
    z1 = q(1) + 1i*q(2);   % w + xi
    z2 = q(3) + 1i*q(4);   % y + zk
    % multiply i-th column of Q by quaternion q:
    % (Q(:,i) + 0*j) * (z1 + z2*j) = Q(:,i)*z1 + Q(:,i)*z2*j
    Ust1(:, i) = Q(:, i) * z1;
    Ust2(:, i) = Q(:, i) * z2;
end

% --- infinitesimal part: S anti-Hermitian, UI = Ust * S
% S1: complex anti-Hermitian
A1 = randn(n) + 1i*randn(n);
S1 = scaleS * (A1 - A1') / 2;
% S2: complex symmetric
A2 = randn(n) + 1i*randn(n);
S2 = scaleS * (A2 + A2.') / 2;
% UI = Ust * S (quaternion matrix product)
UI1 = Ust1 * S1 - Ust2 * conj(S2);
UI2 = Ust1 * S2 + Ust2 * conj(S1);

U = struct('st1', Ust1, 'st2', Ust2, 'I1', UI1, 'I2', UI2);
end
