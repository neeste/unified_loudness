function [pr, lb] = dng_predict(C, X, q, G)
%DNG_PREDICT  CLS predictions with loudness = sum over fiber groups of Eq. 3 DN at every sample, minus silence.
%   Ar = L0 + G.r, x1 = Ar/(1+Ar/G.Asat), x2 = G.w Ar; N = sum_g DN(x_g) - same for silence; q = [p sigma log10 s0].
dn = @(S) ul_readout_dn_eq2(S, C.dz, C.Z_DIST, q(1), q(2), q(3));
grp = @(S) dn(S ./ (1 + S / G.Asat)) + dn(G.w * S);
N0 = grp(G.r * ones(1, 60, 'single'));
    function N = pool(S)
        S = double(S) + G.r; N = grp(S) - N0; N = mean(N, 4);
        N = reshape(N, size(S, 1), size(S, 2), size(S, 3));
    end
Nt = reshape(pool(X.tone), 8, []); pr = struct();
for i = 1:numel(C.ALL_K)
    k = C.ALL_K{i}; N = pool(X.(k));
    N = reshape(mean(N, 2), size(N, 1), size(N, 3));
    pr.(k) = ul_ddb_from_N(N, Nt, C.L_EVAL, C.L_TONE_GRID);
end
g1k = cummax(Nt(4, :)) + linspace(0, 1e-12, numel(C.L_TONE_GRID));
lb = ul_np_interp(reshape(pool(X.leib), 1, []), g1k, C.L_TONE_GRID) - 60; lb = lb(:).';
end
