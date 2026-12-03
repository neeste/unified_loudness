function X = uni_feat_pooled(St, Aint, cyc, fms, seg_s, dz, w0, wm)
%UNI_FEAT_POOLED  Pooled-loudness DV: NEA across CF of the loudness channel and of each
%   modulation channel (same windows as uni_feat_cyc). Columns: [ln N0, ln(Nm_j + Aint)].
Xp = uni_feat_cyc(St, 0, cyc, fms, seg_s);       % ln of per-CF values, Aint added after pooling
[n, K, J, ~] = size(St.Aseg);
V = exp(Xp); X = zeros(size(V, 1), J + 1);
for i = 1:size(V, 1)
    dc = V(i, 1:K).'; Ns = dz * sum(dc); W = max(Ns / max(max(dc), 1e-30), 1);
    X(i, 1) = log(Ns * W ^ (-w0));
    X(i, 2:end) = log(uni_pool_mod(reshape(V(i, K+1:end), K, J), dz, wm) + Aint);
end
end
