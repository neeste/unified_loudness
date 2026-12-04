function X = nea_cache_avg(C, pt, P, tms)
%NEA_CACHE_AVG  As nea_cache, but Mx holds the across-CF max of the TIME-AVERAGED L0 (max_k mean_t L0_k), repeated over T,
%   so that nea_predict mode -1 gives NEA on the time-averaged rate pattern (as DN mode avg). Original: CLS cache for NEA weighting tests. Per stimulus (... x T): Ns (across-CF sum of L0),
%   Mx (across-CF max of L0), and Mk(..., k, T): across-CF max of L0 after a further first-order
%   lowpass with time constant tms(k) (a max taken over smoothed channels).
fs = C.FS_ENV; a0 = exp(-1 / (P.tau0 * fs)); pe = C.peri; T = size(pe.env_tone, 3); nk = numel(tms);
    function [Ns, Mx, Mk] = one(env, L)
        L0 = filter(1 - a0, [1, -a0], ul_periph_rate(env, L, pt), [], 2);
        Ns = sum(L0, 1); Mx = repmat(max(mean(L0, 2), [], 1), 1, size(L0, 2)); Mk = zeros(nk, T);
        for k = 1:nk, b = exp(-1 / (tms(k) * fs)); Mk(k, :) = max(filter(1 - b, [1, -b], L0, [], 2), [], 1); end
    end
    function S = run_set(getenv, n1, n2, levels)
        nl = numel(levels); S.Ns = zeros(n1, n2, nl, T); S.Mx = S.Ns; S.Mk = zeros(n1, n2, nl, nk, T);
        for i1 = 1:n1, for i2 = 1:n2
            e = getenv(i1, i2);
            for il = 1:nl, [S.Ns(i1, i2, il, :), S.Mx(i1, i2, il, :), S.Mk(i1, i2, il, :, :)] = one(e, levels(il)); end
        end, end
    end
sq = @(A, j) reshape(A(j, :, :), size(A, 2), size(A, 3));
sq4 = @(A, j, k) reshape(A(j, k, :, :), size(A, 3), size(A, 4));
X.tone = run_set(@(j, k) sq(pe.env_tone, j), 8, 1, C.L_TONE_GRID);
X.UW_qoct = run_set(@(j, k) sq(pe.env_sam_qoct, j), 8, 1, C.L_EVAL);
X.UW_1oct = run_set(@(j, k) sq(pe.env_sam_1oct, j), 8, 1, C.L_EVAL);
X.UW_20Hz = run_set(@(j, k) sq(pe.env_sam_20, j), 8, 1, C.L_EVAL);
X.UW_100Hz = run_set(@(j, k) sq(pe.env_sam_100, j), 8, 1, C.L_EVAL);
nt = size(pe.env_noise_qoct, 2);
X.BT_qoct = run_set(@(j, k) sq4(pe.env_noise_qoct, j, k), 8, nt, C.L_EVAL);
X.BT_1oct = run_set(@(j, k) sq4(pe.env_noise_1oct, j, k), 8, nt, C.L_EVAL);
nb = size(pe.env_leibold, 1);
X.leib = run_set(@(j, k) sq(pe.env_leibold, j), nb, 1, 60);
end
