function St = uni_am_stats(make_x, Lspl, ntok, pt, cfs, dz, P, win_s)
%UNI_AM_STATS  Token statistics of the stage-5 read-outs for one stimulus condition.
%   make_x(tok) returns a 32-kHz waveform at 0 dB re unit RMS. For each of
%   ntok tokens the front end is run at Lspl dB, and the log pooled
%   read-outs [ln N0, ln Nm(1..J)] and the log profile [ln dc_k, ln A_kj]
%   are stored. Returns their means and variances across tokens.
%   win_s = [t_start t_end] analysis window (s).
FB = [];
J = numel(P.mod_cfs);
lp = zeros(ntok, 1 + J); lq = zeros(ntok, 60, 1 + J);
rp = lp; rq = lq;
for tok = 1:ntok
    [e, FB] = uni_fb(make_x(tok), FB);
    T = size(e, 2); t = (0:T-1) / 4000;
    win = t >= win_s(1) & t < win_s(2);
    R = uni_frontend(uni_rate(e, Lspl, pt, P), 4000, cfs, P, win);
    N0 = uni_pool_loudness(R.Ns, R.Mx, dz, P.w0, P.l_read, win);
    Nm = uni_pool_mod(R.A, dz, P.wm);
    rp(tok, :) = [N0, Nm]; rq(tok, :, :) = reshape([R.dc, R.A], 1, 60, 1 + J);
    lp(tok, :) = log([N0, max(Nm, P.mod_floor)]);
    lq(tok, :, :) = reshape(log([max(R.dc, 1e-12), max(R.A, P.mod_floor)]), 1, 60, 1 + J);
end
St.mu = mean(lp, 1); St.var = var(lp, 0, 1);
St.mu_k = reshape(mean(lq, 1), 60, 1 + J); St.var_k = reshape(var(lq, 0, 1), 60, 1 + J);
St.raw_p = rp; St.raw_q = rq;   % linear read-outs per token, for uni_stats_floor
end
