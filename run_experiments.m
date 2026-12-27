% RUN_EXPERIMENTS  Reproduce every table and figure of the paper
%
%   "Induced p->q Norms of Dual Quaternion Matrices:
%    Theory and Power Iterations"
%
% Usage (from the matlab directory):
%     run_experiments            % everything (~10-20 min)
%     run_experiments('fig1')    % a single stage: table1, fig1, fig2, fig4, fig5
%
% Outputs:
%   exp/table1.txt    exact values vs DQ-PM          (paper Table 1)
%   dq_figs/fig1.pdf  DQ-PM convergence curves       (paper Figure 1)
%   dq_figs/fig2.pdf  norm curves vs q               (paper Figure 2)
%   dq_figs/fig5.pdf  DQ algebraic properties         (paper Figure 3)
%   dq_figs/fig4.pdf  SE(3) error propagation         (paper Figure 4)

function run_experiments(stage)
if nargin < 1 || isempty(stage), stage = 'all'; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
figdir = fullfile(here, '..', 'dq_figs');
expdir = fullfile(here, 'exp');
if ~exist(figdir, 'dir'), mkdir(figdir); end
if ~exist(expdir, 'dir'), mkdir(expdir); end

switch stage
    case 'table1', do_table1(expdir);
    case 'fig1',   do_fig1(figdir);
    case 'fig2',   do_fig2(figdir);
    case 'fig4',   do_fig4(figdir);
    case 'fig5',   do_fig5(figdir);
    case 'all'
        do_table1(expdir);
        do_fig1(figdir);
        do_fig2(figdir);
        do_fig4(figdir);
        do_fig5(figdir);
    otherwise
        error('unknown stage %s', stage);
end
end

% ======================================================================
%  Table 1: exact formulas vs multistart DQ-PM
% ======================================================================
function do_table1(expdir)
rng(101);
fid = fopen(fullfile(expdir, 'table1.txt'), 'w');
fprintf(fid, 'Table 1: exact values vs multistart DQ power method\n');
fprintf(fid, '%-18s %6s %6s  %22s  %22s  %10s %10s\n', 'matrix', 'p', 'q', ...
    'exact [st, I]', 'DQ-PM [st, I]', 'err st', 'err I');
pq = [1.5 3; 3 1.5; 2 4; 4 2];
n = 6;
for c = 1:size(pq, 1)
    p = pq(c, 1); q = pq(c, 2);
    % ---- diagonal
    a = dq_randn(n, 1, 1e-2);
    [est, eI] = dqnorm_diag(a, p, q);
    D = struct('st1', diag(a.st1), 'st2', diag(a.st2), ...
               'I1', diag(a.I1), 'I2', diag(a.I2));
    nu = pm_multistart(D, p, q);
    fprintf(fid, '%-18s %6.2f %6.2f  [%10.6f,%10.3e]  [%10.6f,%10.3e]  %9.1e %9.1e\n', ...
        'diagonal', p, q, est, eI, nu(1), nu(2), ...
        abs(nu(1)-est)/max(1,est), abs(nu(2)-eI)/max(1,abs(eI)));
    % ---- rank one
    u = dq_randn(n+1, 1, 1e-2);  v = dq_randn(n, 1, 1e-2);
    [est, eI] = dqnorm_rank1(u, v, p, q);
    nu = pm_multistart(dq_outer(u, v), p, q);
    fprintf(fid, '%-18s %6.2f %6.2f  [%10.6f,%10.3e]  [%10.6f,%10.3e]  %9.1e %9.1e\n', ...
        'rank-one u v*', p, q, est, eI, nu(1), nu(2), ...
        abs(nu(1)-est)/max(1,est), abs(nu(2)-eI)/max(1,abs(eI)));
    % ---- random Gaussian (no closed form, PM values only). The draws
    % stay in the seeded stream so that the diagonal and rank-one rows
    % of the later configurations reproduce the printed values.
    A = dq_randn(n, n, 1e-2);
    nu = pm_multistart(A, p, q);
    fprintf(fid, '%-18s %6.2f %6.2f  %22s  [%10.6f,%10.3e]  %9s %9s\n', ...
        'random Gaussian', p, q, '(no formula)', nu(1), nu(2), '-', '-');
end
fclose(fid);
fprintf('table1.txt written\n');
end

function nu = pm_multistart(A, p, q)
% Multistart DQ power method: 10 random starts, keep the
% lexicographically best certified value.
nu = [0, 0];
n = size(A.st1, 2);
for s = 1:10
    x0 = dq_randn(n, 1, 1);
    ns = dq_pm(A, p, q, x0, 1e-13, 500);
    if ns(1) > nu(1) + 1e-14, nu = ns;
    elseif abs(ns(1) - nu(1)) <= 1e-12 && ns(2) > nu(2), nu = ns; end
end
end



% ======================================================================
%  Fig 1: DQ-PM convergence curves
% ======================================================================
function do_fig1(figdir)
rng(303);
A = dq_randn(50, 50, 1e-2);
pq = [1.5 2; 2 4; 3 3; 2 2];
cols = {[0 0.45 0.74], [0.85 0.33 0.10], [0.47 0.67 0.19], [0.49 0.18 0.56]};
figure('Position', [100 100 1000 400]);
% --- panel (a): KKT residual
subplot(1, 2, 1); hold on;
for c = 1:size(pq, 1)
    [~, ~, k, hist] = dq_pm(A, pq(c,1), pq(c,2), [], 1e-14, 300);
    h = hist(1:k, :);
    plot(1:k, 10 .^ max(h(:, 3), -16), '-', 'Color', cols{c}, 'LineWidth', 1.3);
end
set(gca, 'YScale', 'log');
xlabel('iteration k'); ylabel('KKT residual');
title('(a) KKT residual');
legend({'p=1.5,q=2', 'p=2,q=4', 'p=3,q=3', 'p=2,q=2'}, 'Location', 'southwest');
grid on;
% --- panel (b): quotient convergence (standard and infinitesimal parts)
subplot(1, 2, 2); hold on;
for c = 1:size(pq, 1)
    [~, ~, k, hist] = dq_pm(A, pq(c,1), pq(c,2), [], 1e-14, 300);
    h = hist(1:k, :);
    plot(1:k, h(:, 1), '-', 'Color', cols{c}, 'LineWidth', 1.3);
    plot(1:k, h(:, 2)*10, '--', 'Color', cols{c}, 'LineWidth', 1.0);
end
xlabel('iteration k'); ylabel('quotient \nu_k (dashed: 10 \times infinitesimal part)');
title('(b) monotone quotients');
grid on;
export_fig_pdf(fullfile(figdir, 'fig1.pdf'));
fprintf('fig1.pdf written\n');
end

% ======================================================================
%  Fig 2: norm curves vs q, with diagonal analytic cross-check
% ======================================================================
function do_fig2(figdir)
rng(404);
n = 10;
A = dq_randn(n, n, 1e-2);
% Panel (a): random matrix, supercontractive regime q > p (no singularity
% of the diagonal exponent); panel (b): diagonal matrix in the p > q
% regime where the exact formula is nontrivial, away from q -> p.
qs = 3.5:0.25:8;
ps = [1.5 2 3];
cols = {[0 0.45 0.74], [0.85 0.33 0.10], [0.47 0.67 0.19]};
figure('Position', [100 100 1000 400]);
subplot(1, 2, 1); hold on;
for c = 1:numel(ps)
    vs = zeros(size(qs));  vI = zeros(size(qs));
    for i = 1:numel(qs)
        nu = pm_multistart(A, ps(c), qs(i));
        vs(i) = nu(1);  vI(i) = nu(2);
    end
    plot(qs, vs, '-', 'Color', cols{c}, 'LineWidth', 1.4);
    plot(qs, vI, '--', 'Color', cols{c}, 'LineWidth', 1.0);
end
xlabel('q'); ylabel('||A||_{p->q}');
title('(a) random dual quaternion matrix');
legend({'p=1.5 standard', 'p=1.5 infinitesimal', 'p=2 standard', 'p=2 infinitesimal', 'p=3 standard', 'p=3 infinitesimal'}, ...
    'Location', 'northeast', 'FontSize', 7);
grid on;
% --- panel (b): diagonal matrix, analytic formula vs PM (p > q regime)
subplot(1, 2, 2); hold on;
qs2 = 1.5:0.1:3.1;
ps2 = [4 5];
cols2 = {[0.49 0.18 0.56], [0.5 0.5 0.5]};
a = dq_randn(n, 1, 1e-2);
D = struct('st1', diag(a.st1), 'st2', diag(a.st2), ...
           'I1', diag(a.I1), 'I2', diag(a.I2));
for c = 1:numel(ps2)
    vs = zeros(size(qs2));  vI = zeros(size(qs2));
    es = zeros(size(qs2));  eI = zeros(size(qs2));
    for i = 1:numel(qs2)
        nu = pm_multistart(D, ps2(c), qs2(i));
        vs(i) = nu(1);  vI(i) = nu(2);
        [es(i), eI(i)] = dqnorm_diag(a, ps2(c), qs2(i));
    end
    plot(qs2, es, '-', 'Color', cols2{c}, 'LineWidth', 1.6);
    plot(qs2, vs, 'o', 'Color', cols2{c}, 'MarkerSize', 3.5);
    plot(qs2, eI, ':', 'Color', cols2{c}, 'LineWidth', 1.2);
    plot(qs2, vI, 'x', 'Color', cols2{c}, 'MarkerSize', 4);
end
xlabel('q'); ylabel('||D||_{p->q}');
title('(b) diagonal p>q: formula (lines) vs PM (marks)');
grid on;
export_fig_pdf(fullfile(figdir, 'fig2.pdf'));
fprintf('fig2.pdf written\n');
end



% ======================================================================
%  fig4.pdf = paper Figure 4: SE(3) chain error propagation
% ======================================================================
function do_fig4(figdir)
rng(606);
Ks = 2:2:24;
pqs = [2 2; 2 4; 3 3; 1.5 2];
cols = {[0 0.45 0.74], [0.85 0.33 0.10], [0.47 0.67 0.19], [0.49 0.18 0.56]};
NN = zeros(numel(Ks), numel(pqs));   % PM norms
MM = zeros(numel(Ks), numel(pqs));   % MC maxima
Nmc = 4000;
for ik = 1:numel(Ks)
    K = Ks(ik);
    G = chain_matrix(K);
    for c = 1:size(pqs, 1)
        p = pqs(c, 1); q = pqs(c, 2);
        nu = pm_multistart(G, p, q);
        NN(ik, c) = nu(1);
        % Monte Carlo: random unit l_p dual quaternion perturbations
        best = 0;
        for s = 1:Nmc
            d = dq_randn(K, 1, 1);
            dd = dq_normalize(d, p);
            [vs, ~] = dq_vnorm(dq_mv(G, dd), q);
            best = max(best, vs);
        end
        MM(ik, c) = best;
    end
end
figure('Position', [100 100 1000 400]);
subplot(1, 2, 1); hold on;
for c = 1:size(pqs, 1)
    plot(Ks, NN(:, c), '-o', 'Color', cols{c}, 'LineWidth', 1.4, 'MarkerSize', 4);
end
xlabel('chain length K'); ylabel('||G||_{p->q} (standard part)');
title('(a) worst-case error amplification');
legend({'p=2,q=2', 'p=2,q=4', 'p=3,q=3', 'p=1.5,q=2'}, 'Location', 'northwest');
grid on;
subplot(1, 2, 2); hold on;
for c = 1:size(pqs, 1)
    plot(Ks, MM(:, c) ./ NN(:, c), '-o', 'Color', cols{c}, 'LineWidth', 1.4, ...
        'MarkerSize', 4);
end
xlabel('chain length K'); ylabel('MC max / ||G||_{p->q}');
title('(b) tightness of the norm bound (Monte Carlo)');
ylim([0 1.1]); grid on;
export_fig_pdf(fullfile(figdir, 'fig4.pdf'));
fprintf('fig4.pdf written\n');
end

function G = chain_matrix(K)
% Chain matrix for SE(3) error propagation: rows track the end-effector
% (row 1) and a mid-chain frame (row 2); columns are joint perturbations.
% T_k = q_k + eps*(t_k/2)*q_k are random unit dual quaternions.
mid = max(2, ceil(K/2));
T = cell(K, 1);
for k = 1:K
    ax = randn(3, 1);  ax = ax / norm(ax);
    th = 0.25 * rand;
    qk = [cos(th/2); sin(th/2)*ax];               % unit quaternion (w;x,y,z)
    tk = 0.4 * randn(3, 1);
    % quaternion to complex pair: z1 = w + i x, z2 = y + i z
    z1 = qk(1) + 1i*qk(2);  z2 = qk(3) + 1i*qk(4);
    % p = (1/2) t q with t the pure translation quaternion
    tq = qmul_scalar([0; tk], qk) / 2;
    p1 = tq(1) + 1i*tq(2);  p2 = tq(3) + 1i*tq(4);
    T{k} = struct('st1', z1, 'st2', z2, 'I1', p1, 'I2', p2);
end
% suffix products W_k = T_K ... T_k (right-to-left composition;
% W_{K+1} = 1): the end-effector sees the perturbation of joint k
% propagated through all later transforms T_K ... T_{k+1} = W_{k+1}.
W = cell(K+1, 1);
one = struct('st1', 1, 'st2', 0, 'I1', 0, 'I2', 0);
W{K+1} = one;
for k = K:-1:1
    W{k} = dq_smul(W{k+1}, T{k});
end
% mid-chain suffix products (frame `mid` sees only joints up to mid)
W2 = cell(mid+1, 1);
W2{mid+1} = one;
for k = mid:-1:1
    W2{k} = dq_smul(W2{k+1}, T{k});
end
G = dq_zeros(2, K);
for k = 1:K
    g1 = W{min(k+1, K+1)};                 % T_K ... T_{k+1}
    if k <= mid
        g2 = W2{min(k+1, mid+1)};          % T_mid ... T_{k+1}
    else
        g2 = one;  g2.st1 = 0;
    end
    G.st1(1, k) = g1.st1;  G.st2(1, k) = g1.st2;
    G.I1(1, k)  = g1.I1;   G.I2(1, k)  = g1.I2;
    G.st1(2, k) = g2.st1;  G.st2(2, k) = g2.st2;
    G.I1(2, k)  = g2.I1;   G.I2(2, k)  = g2.I2;
end
end

function c = qmul_scalar(a, b)
% Quaternion product c = a*b with (w;x,y,z) storage.
c = [a(1)*b(1) - a(2:4)'*b(2:4);
     a(1)*b(2:4) + b(1)*a(2:4) + cross(a(2:4), b(2:4))];
end

function export_fig_pdf(fname)
% Export current figure to PDF with page size matched to the figure,
% avoiding page-area clipping.
pos = get(gcf, 'Position');
set(gcf, 'PaperUnits', 'points');
set(gcf, 'PaperSize', pos(3:4));
set(gcf, 'PaperPosition', [0 0 pos(3) pos(4)]);
saveas(gcf, fname, 'pdf');
end

% ======================================================================
%  fig5.pdf = paper Figure 3: DQ algebraic properties (submultiplicativity + unitary invariance)
% ======================================================================
function do_fig5(figdir)
rng(707);
figure('Position', [100 100 1000 400]);

% --- Panel (a): submultiplicativity nilpotent bilinear coupling
% For fixed A, B, vary the infinitesimal scale of B_I and show the
% infinitesimal part of ||AB|| is bounded by the bilinear form
% alpha0*beta1 + alpha1*beta0, with the quadratic term alpha1*beta1
% exactly zero by nilpotency.
p = 2; q = 2; r = 2;
n = 6;
A = dq_randn(n, n, 1e-2);
B0 = dq_randn(n, n, 1e-2);
scales = linspace(0, 0.05, 12);
nuI_actual = zeros(size(scales));
nuI_bilin = zeros(size(scales));
nuI_quad  = zeros(size(scales));
nuA = pm_multistart(A, r, q);
a0 = nuA(1); a1 = nuA(2);
for i = 1:numel(scales)
    sc = scales(i);
    B = struct('st1', B0.st1, 'st2', B0.st2, ...
               'I1', sc*B0.I1, 'I2', sc*B0.I2);
    AB = dq_mm(A, B);
    nuAB = pm_multistart(AB, p, q);
    nuB = pm_multistart(B, p, r);
    b0 = nuB(1); b1 = nuB(2);
    nuI_actual(i) = nuAB(2);
    nuI_bilin(i)  = a0*b1 + a1*b0;
    nuI_quad(i)   = a0*b1 + a1*b0 + a1*b1;
end
subplot(1, 2, 1); hold on;
plot(scales, nuI_bilin, 'b-', 'LineWidth', 1.5);
plot(scales, nuI_actual, 'ro', 'MarkerSize', 5);
plot(scales, nuI_quad, 'k--', 'LineWidth', 1.0);
xlabel('infinitesimal scale of B_I');
ylabel('infinitesimal part of ||AB||_{p->q}');
title('(a) nilpotent bilinear coupling (p=q=r=2)');
legend({'bilinear bound a_0*b_1+a_1*b_0', ...
        'actual ||AB||^I', ...
        'quadratic +a_1*b_1 (killed by eps^2=0)'}, ...
        'Location', 'northwest', 'FontSize', 7);
grid on;

% --- Panel (b): DQ-unitary invariance of the spectral norm
% For 20 random instances, show relative errors of ||VAU|| vs ||A||
% in both layers; both should be near zero.
Ninst = 20;
relerr_st = zeros(Ninst, 1);
relerr_I  = zeros(Ninst, 1);
for t = 1:Ninst
    m = 4 + floor(rand*3);
    n = 4 + floor(rand*3);
    A = dq_randn(m, n, 1e-2);
    U = dq_dqunitary(n);
    V = dq_dqunitary(m);
    VAU = dq_mm(dq_mm(V, A), U);
    nuA = pm_multistart(A, 2, 2);
    nuVAU = pm_multistart(VAU, 2, 2);
    relerr_st(t) = abs(nuVAU(1) - nuA(1)) / max(1, nuA(1));
    relerr_I(t)  = abs(nuVAU(2) - nuA(2)) / max(1e-10, abs(nuA(2)));
end
fprintf('fig5 panel (b): max rel err st %.2e, I %.2e over %d instances\n', ...
    max(relerr_st), max(relerr_I), Ninst);
subplot(1, 2, 2); hold on;
bar(1:Ninst, relerr_st, 'FaceColor', [0 0.45 0.74], 'FaceAlpha', 0.7);
bar(1:Ninst, relerr_I, 'FaceColor', [0.85 0.33 0.10], 'FaceAlpha', 0.7);
xlabel('instance');
ylabel('relative error |VAU| / |A| - 1');
title('(b) DQ-unitary invariance (blue: st, red: I)');
legend({'standard layer', 'infinitesimal layer'}, 'Location', 'northeast');
set(gca, 'YScale', 'log');
ylim([1e-16 1e-2]);
grid on;

export_fig_pdf(fullfile(figdir, 'fig5.pdf'));
fprintf('fig5.pdf written\n');
end
