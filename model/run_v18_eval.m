%RUN_V18_EVAL  Thresholds for the run_v18_cycles conditions. Variant 1 (default) uses its Version 9
%   fit (v13_1); variant 2 (order-4 skirt) is shown with its own fit (v17_3) and with the default
%   parameters. Writes results/v18_cycles.json.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); addpath(fullfile(here, 'src')); addpath(here);
conds = {'v_4_cont', 'v_4_cont_w600', 'v_4_cont_w550', 'vlong_4_cont_w650', 'v_4_1cyc', 'v_2.5_cont', 'v_2.5_cont_w550', 'vlong_4_cont', 'd_2.5_400', 'd_2.5_800', 'd_4_250', 'd_4_400', 'd_4_500'};
bp = @(f) local_best(fullfile(here, 'results', f));
cfgs = {1, bp('v13_1_fit_grid.mat'), 'default'; 2, bp('v17_3_fit_grid.mat'), 'order4 own fit'; 2, bp('v13_1_fit_grid.mat'), 'order4 default params'};
out = struct();
for i = 1:numel(conds)
    fprintf('%-13s', conds{i});
    for k = 1:3
        H = load(fullfile(here, 'results', sprintf('v18_%d_%s.mat', cfgs{k,1}, conds{i}))); b = cfgs{k,2};
        J = size(H.Sref.Aseg, 3); fms = 4 * 2 .^ (0:J-1);
        F = @(S) uni_feat_cyc(S, b.Aint, b.c, fms, H.seg); Xr = F(H.Sref);
        th = threshold_m(cellfun(@(S) uni_dprime_cov(F(S), Xr, b.s0, b.sm, 'cov', 60), H.St), H.mdb);
        fprintf(' | %s %6.1f', cfgs{k,3}, th); out.(strrep(strrep(conds{i}, '.', 'p'), '-', '_')).(strrep(cfgs{k,3}, ' ', '_')) = th;
    end
    fprintf('\n'); fflush(stdout);
end
fid = fopen(fullfile(here, 'results', 'v18_cycles.json'), 'w'); fprintf(fid, '%s', jsonencode(out)); fclose(fid);
