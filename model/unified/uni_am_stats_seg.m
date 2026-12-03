function St = uni_am_stats_seg(make_x, Lspl, ntok, pt, cfs, dz, P, win_s)
%UNI_AM_STATS_SEG  Per-token, per-segment linear read-outs (needs P.seg_s > 0).
%   St.dc : ntok x 60 loudness-channel mean; St.Aseg : ntok x 60 x J x nseg.
FB = []; J = numel(P.mod_cfs);
for tok = 1:ntok
    [e, FB] = uni_fb(make_x(tok), FB);
    T = size(e, 2); t = (0:T-1) / 4000;
    win = t >= win_s(1) & t < win_s(2);
    R = uni_frontend(uni_rate(e, Lspl, pt, P), 4000, cfs, P, win);
    if tok == 1, ns = size(R.Aseg, 3); St.dc = zeros(ntok, 60); St.Aseg = zeros(ntok, 60, J, ns); end
    St.dc(tok, :) = R.dc.'; St.Aseg(tok, :, :, :) = reshape(R.Aseg, 1, 60, J, ns);
end
end
