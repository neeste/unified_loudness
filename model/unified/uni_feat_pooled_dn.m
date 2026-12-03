function X = uni_feat_pooled_dn(St, Aint, cyc, fms, seg_s, dz, q, wm, ZD)
%UNI_FEAT_POOLED_DN  As uni_feat_pooled, with the loudness term pooled by Eq. 3 (DN, q = [p sigma log10 s0])
%   instead of NEA; modulation channels pooled by NEA with weight wm.
Xp = uni_feat_cyc(St, 0, cyc, fms, seg_s);
[~, K, J, ~] = size(St.Aseg);
V = exp(Xp); X = zeros(size(V, 1), J + 1);
X(:, 1) = log(max(ul_readout_dn_eq2(V(:, 1:K), dz, ZD, q(1), q(2), q(3)), 1e-30));
for i = 1:size(V, 1), X(i, 2:end) = log(uni_pool_mod(reshape(V(i, K+1:end), K, J), dz, wm) + Aint); end
end
