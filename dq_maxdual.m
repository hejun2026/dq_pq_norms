function [vst, vI, idx] = dq_maxdual(ast, aI)
% DQMAXDUAL  Lexicographic max over a list of dual real numbers.
%
% [vst, vI, idx] = DQ_MAXDUAL(ast, aI) maximizes ast + eps*aI first in
% the standard part, then (among near-ties) in the infinitesimal part.

[vst, ~] = max(ast);
tol = 1e-12 * max(1, abs(vst));
sel = find(ast >= vst - tol);
if isempty(sel), sel = 1:numel(ast); end
[vI, jj] = max(aI(sel));
idx = sel(jj);
end
