function x = dq_randn(m, n, scaleI)
% DQRANDN  Random dual quaternion vector/matrix.
%
% x = DQ_RANDN(m, n) returns an m-by-n dual quaternion object
% x = xst + eps*xI whose standard part has i.i.d. standard Gaussian
% quaternion entries and whose infinitesimal part has i.i.d. standard
% Gaussian quaternion entries scaled by SCALEI (default 1e-3, so that
% the infinitesimal part is genuinely small).

if nargin < 3, scaleI = 1e-3; end
if nargin < 2, n = 1; end
% All four complex layers are sampled independently: st1 and st2 must
% NOT share the same random draw (sharing them would leave only two
% real degrees of freedom per quaternion entry).
x = struct('st1', randn(m, n) + 1i * randn(m, n), ...
           'st2', randn(m, n) + 1i * randn(m, n), ...
           'I1',  scaleI * (randn(m, n) + 1i * randn(m, n)), ...
           'I2',  scaleI * (randn(m, n) + 1i * randn(m, n)));
end
