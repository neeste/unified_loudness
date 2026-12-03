function Nm = uni_pool_mod(A, dz, wm)
%UNI_POOL_MOD  Stage 5 for the modulation channels: NEA across CF per channel.
%   A : K x J normalized envelope power (NaN = excluded channel)
%   Nm(j) = (dz*sum_k A_kj)^(1-wm) * (max_k A_kj)^wm over valid k.
J = size(A, 2);
Nm = nan(1, J);
for j = 1:J
    a = A(:, j); a = a(isfinite(a));
    if isempty(a), continue; end
    Ns = dz * sum(a); mx = max(a);
    W = max(Ns / max(mx, 1e-30), 1);
    Nm(j) = Ns * W ^ (-wm);
end
end
