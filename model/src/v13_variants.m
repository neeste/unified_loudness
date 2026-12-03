function [Pv, lab] = v13_variants(P0)
%V13_VARIANTS  The eight linear-MFB front-end variants of run_v13_cache (same order).
Pl = P0; Pl.mod_hp_ratio = 0.5; Pv = {}; lab = {};
A = Pl; A.mod_cfs = [4 8 16 32 64 128 256]; A.env_lp = 300; Pv{end+1} = A; lab{end+1} = 'top256_lp300';
B = Pl; B.mod_cfs = [4 8 16 32 64 128 256 512]; B.env_lp = 1000; Pv{end+1} = B; lab{end+1} = 'top512_lp1000';
for g = [1 3], C = B; C.mfb_adapt_g = g; C.mfb_adapt_tau = 0.1; Pv{end+1} = C; lab{end+1} = sprintf('top512_lp1000_adapt_g%d_tau100', g); end
for vn = [5 20 80], C = B; C.mfb_diff_vnorm = vn; Pv{end+1} = C; lab{end+1} = sprintf('top512_lp1000_diffusion_vnorm%d', vn); end
C = B; C.mfb_dau_loops = 1; C.mfb_dau_min = 0.01; Pv{end+1} = C; lab{end+1} = 'top512_lp1000_dau_loops_min0.01';
end
