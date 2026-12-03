function t = local_thr(H, b, gam)
%LOCAL_THR  Threshold of one condition (H.Sref, H.St over depths H.mdb) for the multiple-looks
%   per-channel observer with parameters b (local_best) and look-noise exponent gam.
J = size(H.Sref.Aseg, 3); fms = 4 * 2 .^ (0:J-1);
d = cellfun(@(S) uni_looks_dprime(uni_looks_prep(S, H.Sref, b.Aint, b.c, fms, H.seg), b.s0, b.sm, gam), H.St);
t = threshold_m(d, H.mdb);
end
