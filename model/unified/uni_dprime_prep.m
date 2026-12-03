function dp = uni_dprime_prep(Q, sigma0, sigmam)
%UNI_DPRIME_PREP  Ideal-observer d' = sqrt(dmu' (S + C)^-1 dmu) from uni_cov_prep output.
if isscalar(sigmam), s2 = sigmam^2 * ones(size(Q.dmu));
else, s2 = ones(size(Q.dmu)); s2(~Q.isdc) = sigmam(Q.ch(~Q.isdc)) .^ 2; end   % one sigma_m per channel
s2(Q.isdc) = sigma0^2;
[R, p] = chol(Q.C + diag(s2));
if p == 0, y = R' \ Q.dmu; dp = sqrt(y' * y); else, dp = sqrt(max(Q.dmu' * ((Q.C + diag(s2)) \ Q.dmu), 0)); end
end
