function [pr, lb] = dn_predict(C, X, q, mode)
%DN_PREDICT  CLS predictions with Eq. 3 (divisive normalization) on the loudness channel.
%   q = [p, sigma_ERB, log10 s0]. mode 'inst': Eq. 3 at every time sample, then mean over time;
%   'avg': Eq. 3 on the per-CF time-mean of L0 (the published static form).
    function N = pool(S)
        if strcmp(mode, 'avg'), S = mean(S, 4); end
        N = ul_readout_dn_eq2(double(S), C.dz, C.Z_DIST, q(1), q(2), q(3));   % n1 x n2 x nL [x T]
        if strcmp(mode, 'inst'), N = mean(N, 4); end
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
