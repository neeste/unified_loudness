function X = uni_cls_cache(C, pt, P)
%UNI_CLS_CACHE  Pooled-loudness inputs (Ns, Mx time series from uni_frontend, stage 4a and the
%   loudness pooling selected by P.l_pool) for every CLS stimulus. Used by uni_cls_predict.
%   tone: 8 x 27 x T; SAM: 8 x nL x T; noise: 8 x ntok x nL x T; leib: 1 x nbw x T (60 dB SPL).
%   (Reconstructed 2026-12-02; the earlier file was not in the archive.)
Q = P; Q.mod_cfs = []; fs = C.FS_ENV; pe = C.peri; T = size(pe.env_tone, 3);
    function [Ns, Mx] = one(env, L)
        R = uni_frontend(uni_rate(env, L, pt, Q), fs, C.cfs, Q); Ns = R.Ns; Mx = R.Mx;
    end
    function S = run_set(getenv, n1, n2, levels)
        S.Ns = zeros(n1, n2, numel(levels), T); S.Mx = S.Ns;
        for i1 = 1:n1, for i2 = 1:n2
            e = getenv(i1, i2);
            for il = 1:numel(levels), [S.Ns(i1, i2, il, :), S.Mx(i1, i2, il, :)] = one(e, levels(il)); end
        end, end
        if n2 == 1, S.Ns = reshape(S.Ns, n1, numel(levels), T); S.Mx = reshape(S.Mx, n1, numel(levels), T); end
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
Lb = run_set(@(j, k) sq(pe.env_leibold, j), nb, 1, 60);
X.leib.Ns = reshape(Lb.Ns, 1, nb, T); X.leib.Mx = reshape(Lb.Mx, 1, nb, T);
end
