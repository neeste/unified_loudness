function St = ad_stats(make_x, Lspl, ntok, V, Pv, win_s)
%AD_STATS  Per-token, per-segment read-outs for several adaptation variants sharing the periphery.
FB = []; nv = numel(Pv); St = cell(1, nv);
for tok = 1:ntok
    [e, FB] = uni_fb(make_x(tok), FB);
    T = size(e, 2); t = (0:T-1) / 4000; win = t >= win_s(1) & t < win_s(2);
    s0 = ul_periph_rate(e, Lspl, V.pt);
    for v = 1:nv
        R = uni_frontend(uni_adapt(s0, 4000, Pv{v}), 4000, V.cfs, Pv{v}, win);
        J = numel(Pv{v}.mod_cfs);
        if tok == 1, ns = size(R.Aseg, 3); St{v}.dc = zeros(ntok, 60); St{v}.Aseg = zeros(ntok, 60, J, ns); end
        St{v}.dc(tok, :) = R.dc.'; St{v}.Aseg(tok, :, :, :) = reshape(R.Aseg, 1, 60, J, ns);
    end
end
end
