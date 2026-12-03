function dp = uni_dprime_stats(Ss, Sr, sigma0, sigmam, task, variant)
%UNI_DPRIME_STATS  Stage 6 with external (token) and internal variance.
%   z_j = (mu_s - mu_r) / sqrt(sigma_j^2 + (var_s + var_r)/2), combined as
%   d' = sqrt(sum z_j^2) over the channels the task uses ('loudness': j = 0;
%   'detect': all). variant 'pooled' uses the NEA read-outs, 'profile' the
%   per-CF array (d'^2 also summed over CF; excluded channels skipped).
switch variant
    case 'pooled', ms = Ss.mu; mr = Sr.mu; v = (Ss.var + Sr.var) / 2;
    case 'profile', ms = Ss.mu_k; mr = Sr.mu_k; v = (Ss.var_k + Sr.var_k) / 2;
end
J = size(ms, 2) - 1;
sg = [sigma0, repmat(sigmam, 1, J)];
z = bsxfun(@rdivide, ms - mr, sqrt(bsxfun(@plus, sg .^ 2, v)));
if strcmp(task, 'loudness'), z = z(:, 1); end
z = z(isfinite(z));
dp = sqrt(sum(z(:) .^ 2));
end
