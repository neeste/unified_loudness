function dp = uni_dprime_indep(S, R, s2)
%UNI_DPRIME_INDEP  Independent-channel d' from feature means and variances (s2 = internal noise variances).
z = (S.mu - R.mu) ./ sqrt(s2 + (S.v + R.v) / 2);
z = z(isfinite(z)); dp = sqrt(sum(z .^ 2));
end
