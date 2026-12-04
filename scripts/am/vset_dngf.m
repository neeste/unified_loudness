function Pv = vset_dngf(P0)
%VSET_DNGF  Fiber-group DN with the frozen ID parameters (Asat 1.0083, w 0.0050, r 0.1): 1 = y1 + y2, 2 = y1, 3 = y2.
B = P0; B.mod_cfs = [4 8 16 32 64 128 256]; B.env_lp = 300; B.mod_hp_ratio = 0.5; B.seg_s = 0.05;
B.ad_type = 'dng'; B.ad_dng = [2.117 3.51 0.592 1.0083 0.0050 0.1]; Pv = cell(1, 3);
for g = 0:2, Pv{g + 1} = B; Pv{g + 1}.ad_grp = g; end
end
