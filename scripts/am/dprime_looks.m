function dp = dprime_looks(Q, s2dc, sigmam, nl)
%DPRIME_LOOKS  dprime_poi with multiple looks: the noise (stimulus covariance and sigma_m) of modulation
%   features in channel j is divided by nl(j) = max(1, T fm_j / cyc), the number of independent decision
%   windows in the observation interval. nl: 1 x (K*(J+1)) per-feature factors (1 for DC features).
s2 = sigmam ^ 2 * ones(size(Q.dmu)); v = s2dc(Q.ok(1:numel(s2dc))); s2(Q.isdc) = v(:);
n = nl(Q.ok); n = n(:); d = 1 ./ sqrt(n);
M = (Q.C .* (d * d.')) + diag(s2 ./ n);
[R, p] = chol(M);
if p == 0, y = R' \ Q.dmu; dp = sqrt(y' * y); else, dp = sqrt(max(Q.dmu' * (M \ Q.dmu), 0)); end
end
