function M = dur_ntime_dn(x, Lg, V, P, a0, q, ZD)
%DUR_NTIME_DN  Eq. 3 (divisive normalization) loudness N(t) of the loudness channel for each level in Lg.
e = uni_fb(x, []); M = zeros(numel(Lg), size(e, 2));
for il = 1:numel(Lg)
    L0 = filter(1 - a0, [1, -a0], uni_rate(e, Lg(il), V.pt, P), [], 2);
    M(il, :) = ul_readout_dn_eq2(L0.', V.dz, ZD, q(1), q(2), q(3)).';
end
end
