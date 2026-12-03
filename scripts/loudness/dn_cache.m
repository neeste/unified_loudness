function X = dn_cache(C, pt, P, ds)
%DN_CACHE  Lowpassed loudness channel L0 per CF, decimated by ds in time: arrays (... x T/ds x 60).
fs = C.FS_ENV; a0 = exp(-1 / (P.tau0 * fs)); pe = C.peri;
    function L = one(env, Lv)
        L0 = filter(1 - a0, [1, -a0], ul_periph_rate(env, Lv, pt), [], 2); L = single(L0(:, 1:ds:end).');
    end
T = numel(1:ds:size(pe.env_tone, 3));
    function S = run_set(getenv, n1, n2, levels)
        S = zeros(n1, n2, numel(levels), T, 60, 'single');
        for i1 = 1:n1, for i2 = 1:n2, e = getenv(i1, i2);
            for il = 1:numel(levels), S(i1, i2, il, :, :) = reshape(one(e, levels(il)), [1 1 1 T 60]); end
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
X.leib = run_set(@(j, k) sq(pe.env_leibold, j), size(pe.env_leibold, 1), 1, 60);
end
