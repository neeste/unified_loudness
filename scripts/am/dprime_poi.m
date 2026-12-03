function dp = dprime_poi(Q, s2dc, sigmam)
%DPRIME_POI  d' = sqrt(dmu' (S + C)^-1 dmu) with per-CF DC-feature noise variances s2dc (1 x ndc,
%   Poisson, in ln units) and modulation-feature noise sigmam.
s2 = sigmam ^ 2 * ones(size(Q.dmu)); v = s2dc(Q.ok(1:numel(s2dc))); s2(Q.isdc) = v(:);
[R, p] = chol(Q.C + diag(s2));
if p == 0, y = R' \ Q.dmu; dp = sqrt(y' * y); else, dp = sqrt(max(Q.dmu' * ((Q.C + diag(s2)) \ Q.dmu), 0)); end
end
