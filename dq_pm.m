function [nu, x, k, hist] = dq_pm(A, p, q, x0, tol, kmax)
% DQPM  Dual quaternion power method for the induced p->q norm.
%
% [nu, x, k, hist] = DQPM(A, p, q, x0, tol, kmax) computes an estimate of
%   ||A||_{p->q} = nu(1) + eps*nu(2)
% for a dual quaternion matrix A and 1 < p, q < Inf, by the iteration
%
%   y  = A x
%   w  = A^* Phi_q(y)
%   x+ = Phi_{p*}(w) / ||Phi_{p*}(w)||_p          (p* = p/(p-1))
%
% (Algorithm 1 in the paper; for p = q = 2 it reduces to the classical
% power method, for d = 1 real data to the Boyd-Higham scheme).
% The quotient nu_k = ||A x_k||_q / ||x_k||_p is nondecreasing in the
% lexicographic dual order (Theorem 27).
%
% Inputs:  A   dual quaternion matrix (struct st1,st2,I1,I2)
%          p,q norm exponents, 1 < p, q < Inf
%          x0  initial dual quaternion vector (optional)
%          tol relative KKT residual tolerance (default 1e-12)
%          kmax maximum iterations (default 200)
% Outputs: nu  [standard, infinitesimal] parts of the norm estimate
%          x   approximate maximizing dual quaternion vector
%          k   number of iterations performed
%          hist  k-by-3 history [nu_st, nu_I, log10(res)]

if nargin < 5 || isempty(tol), tol = 1e-12; end
if nargin < 6 || isempty(kmax), kmax = 200; end
n = size(A.st1, 2);
if nargin < 4 || isempty(x0)
    x0 = dq_randn(n, 1, 1);
end
ps = p / (p - 1);                       % conjugate exponent p*
x = dq_normalize(x0, p);
nu = [0, 0];
hist = zeros(kmax, 3);
res = Inf;
for k = 1:kmax
    y = dq_mv(A, x);
    [nyst, nyI] = dq_vnorm(y, q);
    [nxst, nxI] = dq_vnorm(x, p);
    nu(1) = nyst / nxst;
    nu(2) = (nyI - nu(1) * nxI) / nxst;
    % --- KKT residual: A^* Phi_q(Ax) = (||Ax||_q^q/||x||_p^p) * Phi_p(x)
    phiy = dq_phi(y, q);
    w = dq_mv(dq_adj(A), phiy);
    phix = dq_phi(x, p);
    t_st = nyst^q;  t_I = q * nyst^(q-1) * nyI;        % ||Ax||_q^q
    u_st = nxst^p;  u_I = p * nxst^(p-1) * nxI;        % ||x||_p^p
    s_st = t_st / u_st;
    s_I  = t_I / u_st - t_st * u_I / u_st^2;           % t/u (dual real)
    sw = dq_mulreal(phix, s_st, s_I);
    rst = w.st1 - sw.st1;  rst2 = w.st2 - sw.st2;
    rI1 = w.I1 - sw.I1;    rI2 = w.I2 - sw.I2;
    resst = sqrt(sum(abs(rst).^2 + abs(rst2).^2));
    resI  = sqrt(sum(abs(rI1).^2 + abs(rI2).^2));
    wnorm = sqrt(sum(abs(w.st1).^2 + abs(w.st2).^2));
    res = (resst + resI) / max(wnorm, realmin);
    hist(k, :) = [nu(1), nu(2), log10(max(res, 1e-300))];
    if res < tol
        hist = hist(1:k, :);
        return;
    end
    % --- update
    xnew = dq_normalize(dq_phi(w, ps), p);
    if ~isfinite(nu(1)) || ~isfinite(nu(2)) || ~all(isfinite(xnew.st1))
        break;   % stagnation guard
    end
    x = xnew;
end
hist = hist(1:min(k, size(hist,1)), :);
end
