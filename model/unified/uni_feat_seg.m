function X = uni_feat_seg(St, Aint, k)
%UNI_FEAT_SEG  Feature samples for a decision window of k segments.
%   Segment powers are averaged in blocks of k consecutive segments; every
%   block of every token is one sample (rows). k = Inf uses the whole window.
%   Columns: [ln dc_k (60), ln(A_kj + Aint)] as in uni_feat.
[n, K, J, ns] = size(St.Aseg);
if ~isfinite(k) || k > ns, k = ns; end
nb = floor(ns / k);
A = reshape(St.Aseg(:, :, :, 1:nb*k), n, K, J, k, nb);
A = squeeze(mean(A, 4));                       % n x K x J x nb
A = reshape(permute(A, [1 4 2 3]), n * nb, K * J);
dc = repmat(log(max(St.dc, 1e-12)), [1 1 nb]);
dc = reshape(permute(dc, [1 3 2]), n * nb, K);
X = [dc, log(A + Aint)];
end
