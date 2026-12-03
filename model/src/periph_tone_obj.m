function f = periph_tone_obj(C, th, p3)
%PERIPH_TONE_OBJ  Pure-tone loudness growth objective for the periphery fit
%   (t_obj_8 in SuppPub3.py): RMS of log10 sone errors with the M2c read-out.
pt = ul_unpack_p13(th, C.cfs, C.u_clamp8);
nL = numel(C.L_EVAL);
pred = zeros(8, nL);
for il = 1:nL
    s = ul_periph_rate(C.env_tone_mean_8, C.L_EVAL(il), pt);
    pred(:, il) = pt.C * ul_readout_dn_eq2(s, C.dz, C.Z_DIST, p3(1), p3(2), p3(3));
end
e = log10(max(pred, 1e-6)) - log10(C.TONE_SONES_8);
f = sqrt(mean(e(:) .^ 2));
end
