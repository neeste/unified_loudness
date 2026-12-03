function f = matched_tone_obj(C, mdl, th, p)
%MATCHED_TONE_OBJ  Pure-tone objective with a given read-out (t_obj_m in SuppPub3.py).
pt = ul_unpack_p13(th, C.cfs, C.u_clamp8);
nL = numel(C.L_EVAL);
s8 = zeros(8, nL, 60);
for il = 1:nL, s8(:, il, :) = reshape(ul_periph_rate(C.env_tone_mean_8, C.L_EVAL(il), pt), 8, 1, 60); end
pred = pt.C * max(mdl.fn(s8, zeros(8, nL, 60, numel(C.MFB_CFS)), p), 1e-9);
e = log10(pred) - log10(C.TONE_SONES_8);
f = sqrt(mean(e(:) .^ 2));
end
