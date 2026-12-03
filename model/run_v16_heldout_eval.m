%RUN_V16_HELDOUT_EVAL  Held-out predictions for the Version 8 default front end (v13 variant 1)
%   with internal noise growing below fL, sigma_m,j = sigma_m sqrt(1 + (fL/fm_j)^4). Each fL uses
%   its own best (c, Aint, sigma_m) from the training fit. Writes results/v16_heldout_fL.json.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); addpath(fullfile(here, 'src'));
V = uni_v2_setup(here); parts = {'sr', 'd400', 'd50'}; out = {}; fLg = [0 2 3 4 5 6 8 12];
for fL = fLg
    if fL == 0, f = 'v13_1_fit_grid.mat'; else, f = sprintf('v13_1_fL%g_fit_grid.mat', fL); end
    G = load(fullfile(here, 'results', f)); obj = mean(G.E, 4); [m, k] = min(obj(:)); [ic, ia, is] = ind2sub(size(obj), k);
    c = G.cg(ic); Ai = G.Aig(ia); r = struct('fL', fL, 'fit_rms', sqrt(m), 'fit_sets', sqrt(squeeze(G.E(ic, ia, is, :))).', 'c', c, 'Aint', Ai, 'sigma_m', G.smg(is));
    for p = 1:3
        H = load(fullfile(here, 'results', sprintf('v15_1_heldout_%s.mat', parts{p})));
        J = size(H.Sref.Aseg, 3); fms = 4 * 2 .^ (0:J-1); sm = G.smg(is) * sqrt(1 + (fL ./ fms) .^ 4);
        F = @(S) uni_feat_cyc(S, Ai, c, fms, H.seg); Xr = F(H.Sref); X = cellfun(F, H.St, 'UniformOutput', false);
        th = arrayfun(@(i) threshold_m(cellfun(@(x) uni_dprime_cov(x, Xr, G.s0, sm, 'cov', 60), X(i, :)), H.mdb), 1:numel(H.fm));
        r.(parts{p}) = struct('fm', H.fm, 'thr', th, 'data', H.data, 'rms', sqrt(mean((th - H.data) .^ 2)));
    end
    fprintf('fL %2g | fit %.2f (Viem %.1f) | SR %.1f  D400 %.1f  D50 %.1f | D400 2.5 Hz %.1f (data %.1f), SR 8 Hz %.1f (data %.1f)\n', fL, r.fit_rms, r.fit_sets(1), ...
        r.sr.rms, r.d400.rms, r.d50.rms, r.d400.thr(1), r.d400.data(1), r.sr.thr(1), r.sr.data(1)); fflush(stdout);
    out{end+1} = r; %#ok<SAGROW>
end
fid = fopen(fullfile(here, 'results', 'v16_heldout_fL.json'), 'w'); fprintf(fid, '%s', jsonencode(out)); fclose(fid);
