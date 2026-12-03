function Pv = vset_dng(P0)
%VSET_DNG  Fiber-group DN (ID fit dng1): variants 1 = y1 + y2, 2 = high-SR y1, 3 = low-SR y2.
B = P0; B.mod_cfs = [4 8 16 32 64 128 256]; B.env_lp = 300; B.mod_hp_ratio = 0.5; B.seg_s = 0.05;
B.ad_type = 'dng'; B.ad_dng = [2.117 3.51 0.592 3.655 0.0214]; Pv = cell(1, 3);
for g = 0:2, Pv{g + 1} = B; Pv{g + 1}.ad_grp = g; end
end
