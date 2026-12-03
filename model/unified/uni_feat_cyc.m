function X = uni_feat_cyc(St, Aint, cyc, fms, seg_s)
%UNI_FEAT_CYC  Feature samples with a decision window of about cyc modulation
%   cycles per channel: segment powers are smoothed by a circular moving average
%   of k_j = max(1, round(cyc / (fm_j * seg_s))) segments (capped at the window),
%   so every channel has one sample per segment and token (rows: n * ns).
[n, K, J, ns] = size(St.Aseg);
X = zeros(n * ns, K * (J + 1));
dc = repmat(log(max(St.dc, 1e-12)), [1 1 ns]);
X(:, 1:K) = reshape(permute(dc, [1 3 2]), n * ns, K);
for j = 1:J
    k = min(ns, max(1, round(cyc / (fms(j) * seg_s))));
    A = squeeze(St.Aseg(:, :, j, :));             % n x K x ns
    M = zeros(size(A));
    for s = 0:k-1, M = M + circshift(A, s, 3); end
    M = log(M / k + Aint);
    X(:, K * j + (1:K)) = reshape(permute(M, [1 3 2]), n * ns, K);
end
end
