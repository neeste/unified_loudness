function out = ul_ddb_from_N(N_s, N_t, L_eval, L_grid)
%UL_DDB_FROM_N  Level difference re an equally loud tone (dB).
%   For each frequency row, inverts the tone loudness growth N_t(j,:) on
%   L_grid (made monotone with a running maximum, as in SuppPub3.py) at the
%   stimulus loudness N_s(j,:) and subtracts the stimulus level.
nf = size(N_s, 1);
out = zeros(nf, numel(L_eval));
ramp = linspace(0, 1e-12, numel(L_grid));
for j = 1:nf
    g = cummax(N_t(j, :)) + ramp;
    out(j, :) = ul_np_interp(N_s(j, :), g, L_grid) - L_eval;
end
end
