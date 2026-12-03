%RUN_V19_EVAL  Held-out sets and the Version 11 cycle/window conditions for the multiple-looks
%   per-channel observer (gamma 1 and 2, own training fits), next to the moving-average rule.
here = fileparts(mfilename('fullpath')); addpath(here); addpath(fullfile(here, 'unified')); addpath(fullfile(here, 'src'));
conds = {'v_4_cont', 'vlong_4_cont', 'v_4_1cyc', 'v_2.5_cont', 'd_2.5_400', 'd_2.5_800', 'd_4_250', 'd_4_500'};
parts = {'sr', 'd400', 'd50'}; out = struct();
for gam = [1 2]
    b = local_best(fullfile(here, 'results', sprintf('v13_1_looks_chan_g%g_fit_grid.mat', gam)));
    th = @(H) local_thr(H, b, gam);
    fprintf('gamma %g (c %g, Aint %.3g, sigma_m %.3g)\n', gam, b.c, b.Aint, b.sm);
    for p = 1:3
        H = load(fullfile(here, 'results', sprintf('v15_1_heldout_%s.mat', parts{p})));
        t = arrayfun(@(i) th(struct('Sref', H.Sref, 'St', {H.St(i, :)}, 'mdb', H.mdb, 'seg', H.seg)), 1:numel(H.fm));
        e = sqrt(mean((t - H.data) .^ 2)); out.(sprintf('g%d', gam)).(parts{p}) = struct('fm', H.fm, 'thr', t, 'data', H.data, 'rms', e);
        fprintf('  %-5s RMS %.1f | model %s\n                   data  %s\n', parts{p}, e, sprintf('%6.1f', t), sprintf('%6.1f', H.data));
    end
    for i = 1:numel(conds)
        H = load(fullfile(here, 'results', sprintf('v18_1_%s.mat', conds{i}))); t = th(H);
        out.(sprintf('g%d', gam)).(strrep(conds{i}, '.', 'p')) = t; fprintf('  %-13s %6.1f\n', conds{i}, t);
    end
    fflush(stdout);
end
fid = fopen(fullfile(here, 'results', 'v19_looks_eval.json'), 'w'); fprintf(fid, '%s', jsonencode(out)); fclose(fid);
