function [mu, v] = uni_stats_segj(St, Aint, cyc, fms, seg_s)
%UNI_STATS_SEGJ  Feature means and variances with a decision window per modulation channel.
%   Channel j uses blocks of k_j = max(1, round(cyc / (fm_j * seg_s))) segments
%   (about cyc modulation cycles), capped at the whole window. Every block of
%   every token is one sample. Feature order as in uni_feat (dc, then A by channel).
[n, K, J, ns] = size(St.Aseg);
ldc = log(max(St.dc, 1e-12));
mu = zeros(1, K * (J + 1)); v = mu;
mu(1:K) = mean(ldc, 1); v(1:K) = var(ldc, 0, 1);
for j = 1:J
    k = min(ns, max(1, round(cyc / (fms(j) * seg_s)))); nb = floor(ns / k);
    A = reshape(St.Aseg(:, :, j, 1:nb*k), n, K, k, nb);
    A = log(squeeze(mean(A, 3)) + Aint);                 % n x K x nb
    A = reshape(permute(A, [1 3 2]), n * nb, K);
    idx = K * j + (1:K);
    mu(idx) = mean(A, 1); v(idx) = var(A, 0, 1);
end
end
