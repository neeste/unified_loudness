function Q = uni_cov_prep(Xs, Xr, ndc)
%UNI_COV_PREP  Precompute mean difference and pooled token covariance for uni_dprime_prep.
if nargin < 3, ndc = 60; end
ok = all(isfinite(Xs), 1) & all(isfinite(Xr), 1);
isdc = false(1, numel(ok)); isdc(1:ndc) = true;
ch = [zeros(1, ndc), ceil((1:numel(ok) - ndc) / ndc)];   % modulation channel of each feature (0 = dc)
Xs = Xs(:, ok); Xr = Xr(:, ok);
Q.dmu = (mean(Xs, 1) - mean(Xr, 1)).';
Q.C = (cov(Xs) + cov(Xr)) / 2;
Q.isdc = isdc(ok).'; Q.ch = ch(ok).';
end
