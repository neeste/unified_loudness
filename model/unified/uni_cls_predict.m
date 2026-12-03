function [pr, lb] = uni_cls_predict(C, X, w0, how)
%UNI_CLS_PREDICT  CLS bandwidth/AM effects (dB) with the lowpass loudness channel.
%   Loudness of each stimulus = peak ('max') or mean over the stimulus of
%   NEA-pooled short-term loudness; noise loudness is averaged over tokens
%   (as SuppPub3.py averages token rates). The tone-match inversion is the
%   same as in SuppPub3.py.
pool = @(S) uni_pool_loudness(S.Ns, S.Mx, C.dz, w0, how);
Nt = pool(X.tone);                                     % 8 x 27
pr = struct();
for q = 1:numel(C.ALL_K)
    k = C.ALL_K{q};
    N = pool(X.(k));
    if ndims(N) == 3 || (strncmp(k, 'BT', 2)), N = reshape(mean(N, 2), 8, numel(C.L_EVAL)); end
    pr.(k) = ul_ddb_from_N(N, Nt, C.L_EVAL, C.L_TONE_GRID);
end
g1k = cummax(Nt(4, :)) + linspace(0, 1e-12, numel(C.L_TONE_GRID));
lb = ul_np_interp(pool(X.leib), g1k, C.L_TONE_GRID) - 60;
lb = lb(:).';
end
