function Pv = vset_none(P0)
%VSET_NONE  Frozen AM front end only (no adaptation): Version 8 modulation filterbank.
B = P0; B.mod_cfs = [4 8 16 32 64 128 256]; B.env_lp = 300; B.mod_hp_ratio = 0.5; B.seg_s = 0.05; B.ad_type = 'none'; Pv = {B};
end
