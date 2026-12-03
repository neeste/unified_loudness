function S = ul_compute_sbar_mfb(C, pt, n_freqs, need_mfb)
%UL_COMPUTE_SBAR_MFB  Time-averaged rates (and MFB powers) for all stimuli.
%   Port of compute_sbar_mfb() in SuppPub3.py (without the ER-3A sets).
%   Rates are averaged over 0.12 to 0.38 s; without the MFB every 4th
%   envelope sample is used, as in the Python.
%   Output fields (channels in the last dimension before the MFB band):
%     S.st  (nf x 27 x 60), S.mt (nf x 27 x 60 x 12) tone level grid
%     S.ss.<cond> (nf x 8 x 60), S.mm.<cond> (nf x 8 x 60 x 12)
%     S.slb (nLeib x 60), S.mlb (nLeib x 60 x 12) at 60 dB SPL
if need_mfb, step = 1; else, step = 4; end
sl = (C.SS_START+1):step:C.SS_END;
peri = C.peri;
nB = numel(C.MFB_CFS);

    function [sb, mf] = run_set(envfun, nstim, Lg)
        nL = numel(Lg);
        sb = zeros(nstim, nL, 60);
        if need_mfb, mf = zeros(nstim, nL, 60, nB); else, mf = []; end
        for i = 1:nstim
            e = envfun(i);
            for il = 1:nL
                s_t = ul_periph_rate(e, Lg(il), pt);
                mu = mean(s_t, 2);
                sb(i, il, :) = reshape(mu, 1, 1, 60);
                if need_mfb
                    ac = bsxfun(@times, bsxfun(@minus, s_t, mu), C.SS_WIN);
                    X = fft(ac, [], 2);
                    psd = abs(X(:, 1:floor(C.N_SS/2)+1)) .^ 2 / C.PARSEVAL_DEN;
                    psd(:, 2:end-1) = 2 * psd(:, 2:end-1);
                    psd(:, 1) = 0;
                    mf(i, il, :, :) = reshape(bsxfun(@rdivide, psd, mu.^2 + 1e-12) * C.MFB_MAT.', [1 1 60 nB]);
                end
            end
        end
    end

    function e = env3(A, i)
        e = reshape(A(i, :, sl), 60, numel(sl));
    end

[S.st, S.mt] = run_set(@(i) env3(peri.env_tone, i), n_freqs, C.L_TONE_GRID);
sam = {'UW_qoct', 'env_sam_qoct'; 'UW_1oct', 'env_sam_1oct'; 'UW_20Hz', 'env_sam_20'; 'UW_100Hz', 'env_sam_100'};
for q = 1:size(sam, 1)
    A = peri.(sam{q, 2});
    [S.ss.(sam{q, 1}), S.mm.(sam{q, 1})] = run_set(@(i) env3(A, i), n_freqs, C.L_EVAL);
end
noi = {'BT_qoct', 'env_noise_qoct'; 'BT_1oct', 'env_noise_1oct'};
for q = 1:size(noi, 1)
    A = peri.(noi{q, 2});
    ntok = size(A, 2);
    % stimulus index i runs over (freq, token) with freq fastest
    ef = @(i) reshape(A(mod(i-1, n_freqs)+1, floor((i-1)/n_freqs)+1, :, sl), 60, numel(sl));
    [sb, mf] = run_set(ef, n_freqs * ntok, C.L_EVAL);
    sb = reshape(sb, n_freqs, ntok, numel(C.L_EVAL), 60);
    S.ss.(noi{q, 1}) = reshape(mean(sb, 2), n_freqs, numel(C.L_EVAL), 60);
    if need_mfb
        mf = reshape(mf, n_freqs, ntok, numel(C.L_EVAL), 60, nB);
        S.mm.(noi{q, 1}) = reshape(mean(mf, 2), n_freqs, numel(C.L_EVAL), 60, nB);
    else
        S.mm.(noi{q, 1}) = [];
    end
end
nlb = size(peri.env_leibold, 1);
[slb, mlb] = run_set(@(i) env3(peri.env_leibold, i), nlb, 60);
S.slb = reshape(slb, nlb, 60);
if need_mfb, S.mlb = reshape(mlb, nlb, 60, nB); else, S.mlb = []; end
if ~need_mfb, S.mt = []; end
S.need_mfb = need_mfb;
end
