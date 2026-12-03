function N = ul_readout_dn_eq2(s, dz, zdist, p_val, sigma_erb, log_s0)
%UL_READOUT_DN_EQ2  Eq. (3) of the preprint (named Eq2 in SuppPub3.py): divisive normalization.
%   N = dz * sum_k s_k * ((s_k + s0) / (E_k + s0))^(p-1), with
%   E_k = dz * sum_j s_j exp(-0.5 (|z_k - z_j|/sigma)^2).
sz = size(s); s2 = reshape(s, [], sz(end));
W = exp(-0.5 * (zdist / sigma_erb) .^ 2);
E_wb = dz * (s2 * W.');
pm1 = max(p_val - 1, 0);
s0 = 10 ^ log_s0;
sp = max(s2, 1e-12);
N = dz * sum(sp .* ((sp + s0) ./ (max(E_wb, 1e-12) + s0)) .^ pm1, 2);
N = reshape(N, [sz(1:end-1), 1]);
end
