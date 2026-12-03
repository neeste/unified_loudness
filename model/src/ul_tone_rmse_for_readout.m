function [sone_pct, db_rmse, sone_by_f] = ul_tone_rmse_for_readout(C, mdl, p, pt)
%UL_TONE_RMSE_FOR_READOUT  Pure-tone loudness growth error of a read-out (port of tone_rmse_for_readout).
%   Rates come from the time-averaged envelope (env_tone_mean_8), the loudness
%   constant is refit in log units, and errors are given in percent sones and
%   in dB of tone level.
envm = C.env_tone_mean_8;                 % 8 x 60
nf = size(envm, 1); nL = numel(C.L_EVAL); nG = numel(C.L_TONE_GRID);
nB = numel(C.MFB_CFS);
s8 = zeros(nf, nL, 60);
for il = 1:nL, s8(:, il, :) = reshape(ul_periph_rate(envm, C.L_EVAL(il), pt), nf, 1, 60); end
N_raw = max(mdl.fn(s8, zeros(nf, nL, 60, nB), p), 1e-9);
ts = C.TONE_SONES_8;
logC = mean(log10(ts(:)) - log10(N_raw(:)));
pred = 10^logC * N_raw;
rel2 = ((pred - ts) ./ ts) .^ 2;
sone_pct = 100 * sqrt(mean(rel2(:)));
sone_by_f = 100 * sqrt(mean(rel2, 2)).';
sg = zeros(nf, nG, 60);
for il = 1:nG, sg(:, il, :) = reshape(ul_periph_rate(envm, C.L_TONE_GRID(il), pt), nf, 1, 60); end
Ng = 10^logC * max(mdl.fn(sg, zeros(nf, nG, 60, nB), p), 1e-9);
err = zeros(nf, nL);
ramp = linspace(0, 1e-12, nG);
for j = 1:nf
    g = cummax(Ng(j, :)) + ramp;
    err(j, :) = ul_np_interp(ts(j, :), g, C.L_TONE_GRID) - C.L_EVAL;
end
db_rmse = sqrt(mean(err(:) .^ 2));
end
