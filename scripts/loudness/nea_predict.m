function [pr, lb, Ntok] = nea_predict(C, X, w0, mx, tokrule, tms)
%NEA_PREDICT  CLS predictions (dB re equally loud tone), mean read-out of pooled short-term loudness.
%   mx: 0 = instantaneous across-CF max (default model); k > 0 = max over channels smoothed with tms(k);
%       -1 = W from long-term means (W = mean_t(dz Ns) / mean_t(Mx)), N = mean_t(dz Ns) W^-w0.
%   tokrule: 'meanN' (default: mean loudness over tokens, then match), 'meandB' (match each token, average dB),
%            'pooled' (average Ns and Mx time series over tokens before NEA).
% all arrays are n1 x n2 x nL x T (Mk: n1 x n2 x nL x nk x T); output N is n1 x n2 x nL
    function N = pool(S)
        Nsum = C.dz * S.Ns;
        if mx > 10
            % consistent smoothing: W(t) = LP(dz Ns) / max_k LP(L0_k), applied to the unsmoothed Nsum
            b = exp(-1 / (tms(mx - 10) * C.FS_ENV)); M = reshape(S.Mk(:, :, :, mx - 10, :), size(S.Ns));
            sz = size(Nsum); Lp = reshape(filter(1 - b, [1, -b], reshape(Nsum, [], sz(end)), [], 2), sz);
            Ws = max(Lp ./ max(M, 1e-12), 1); N = mean(Nsum .* Ws .^ (-w0), 4); return
        end
        if mx > 0, M = reshape(S.Mk(:, :, :, mx, :), size(S.Ns)); else, M = S.Mx; end
        if mx == -1
            a = mean(Nsum, 4); W = max(a ./ max(mean(M, 4), 1e-12), 1); N = a .* W .^ (-w0);
        else
            W = max(Nsum ./ max(M, 1e-12), 1); N = mean(Nsum .* W .^ (-w0), 4);
        end
    end
r2 = @(N) reshape(N, size(N, 1), size(N, 3));
Nt = r2(pool(X.tone)); pr = struct(); Ntok = struct();
for q = 1:numel(C.ALL_K)
    k = C.ALL_K{q}; S = X.(k);
    if strncmp(k, 'BT', 2)
        if strcmp(tokrule, 'pooled'), S.Ns = mean(S.Ns, 2); S.Mx = mean(S.Mx, 2); S.Mk = mean(S.Mk, 2); end
        N = pool(S); Ntok.(k) = N;
        if strcmp(tokrule, 'meandB')
            d = zeros(8, numel(C.L_EVAL));
            for t = 1:size(N, 2), d = d + ul_ddb_from_N(reshape(N(:, t, :), 8, []), Nt, C.L_EVAL, C.L_TONE_GRID); end
            pr.(k) = d / size(N, 2); continue
        end
        N = reshape(mean(N, 2), 8, numel(C.L_EVAL));
    else
        N = r2(pool(S));
    end
    pr.(k) = ul_ddb_from_N(N, Nt, C.L_EVAL, C.L_TONE_GRID);
end
g1k = cummax(Nt(4, :)) + linspace(0, 1e-12, numel(C.L_TONE_GRID));
lb = ul_np_interp(reshape(pool(X.leib), 1, []), g1k, C.L_TONE_GRID) - 60; lb = lb(:).';
end
