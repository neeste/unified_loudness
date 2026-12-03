function St = uni_am_stats_multi(make_x, Lspl, ntok, pt, cfs, dz, Pv, win_s)
%UNI_AM_STATS_MULTI  As uni_am_stats_seg for several front-end variants Pv{v} sharing the
%   periphery (gammatone and Eq. 1 run once per token). Returns a cell of structs.
FB = []; nv = numel(Pv); St = cell(1, nv);
for tok = 1:ntok
    [e, FB] = uni_fb(make_x(tok), FB);
    T = size(e, 2); t = (0:T-1) / 4000;
    win = t >= win_s(1) & t < win_s(2);
    s = uni_rate(e, Lspl, pt, Pv{1});
    for v = 1:nv
        R = uni_frontend(s, 4000, cfs, Pv{v}, win);
        J = numel(Pv{v}.mod_cfs);
        if tok == 1, ns = size(R.Aseg, 3); St{v}.dc = zeros(ntok, 60); St{v}.Aseg = zeros(ntok, 60, J, ns); end
        St{v}.dc(tok, :) = R.dc.'; St{v}.Aseg(tok, :, :, :) = reshape(R.Aseg, 1, 60, J, ns);
    end
end
end
