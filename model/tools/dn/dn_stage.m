function R = dn_stage(S, dz, zdist, p, sigma_erb, log_s0)
%DN_STAGE  Per-CF divisive normalization (JASA EL Eq. 3) applied at every time sample.
%   S: (n x 60) rates; R_k = S_k ((S_k + s0) / (E_k + s0))^(p-1), E_k = dz sum_j S_j exp(-0.5 ((z_k - z_j)/sigma)^2).
W = exp(-0.5 * (zdist / sigma_erb) .^ 2); s0 = 10 ^ log_s0;
Sp = max(S, 1e-12); E = max(dz * (Sp * W.'), 1e-12);
R = Sp .* ((Sp + s0) ./ (E + s0)) .^ max(p - 1, 0);
end
