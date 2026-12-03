function Q = cov_prep2(Xs, Xr, ndc)
%COV_PREP2  As uni_cov_prep, and keeps the mask of finite features (Q.ok).
ok = all(isfinite(Xs), 1) & all(isfinite(Xr), 1);
isdc = false(1, numel(ok)); isdc(1:ndc) = true;
Xs = Xs(:, ok); Xr = Xr(:, ok);
Q.dmu = (mean(Xs, 1) - mean(Xr, 1)).'; Q.C = (cov(Xs) + cov(Xr)) / 2; Q.isdc = isdc(ok).'; Q.ok = ok;
end
