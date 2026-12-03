%RUN_V15_HELDOUT_EVAL  Held-out predictions (no refit) for the v13 variants, profile DV, each with its
%   own best-fit (c, Aint, sigma_m) from results/v13_<v>[_cap128]_fit_grid.mat. Writes results/v15_heldout.json.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); addpath(fullfile(here, 'src'));
V = uni_v2_setup(here); [~, lab] = v13_variants(V.P); parts = {'sr', 'd400', 'd50'}; out = {};
for v = 1:8
    for cap = [0 1]
        f = fullfile(here, 'results', sprintf('v13_%d%s_fit_grid.mat', v, repmat('_cap128', 1, cap)));
        if ~exist(f, 'file'), continue; end
        G = load(f); obj = mean(G.E, 4); [m, k] = min(obj(:)); [ic, ia, is] = ind2sub(size(obj), k);
        c = G.cg(ic); Ai = G.Aig(ia); sm = G.smg(is); r = struct('v', v, 'label', lab{v}, 'cap128', cap, 'fit_rms', sqrt(m), 'c', c, 'Aint', Ai, 'sigma_m', sm);
        for p = 1:3
            H = load(fullfile(here, 'results', sprintf('v15_%d_heldout_%s.mat', v, parts{p})));
            J = size(H.Sref.Aseg, 3); if cap, J = 6; end; fms = 4 * 2 .^ (0:J-1);
            F = @(S) uni_feat_cyc(setfield(S, 'Aseg', S.Aseg(:, :, 1:J, :)), Ai, c, fms, H.seg);
            Xr = F(H.Sref); X = cellfun(F, H.St, 'UniformOutput', false);
            th = arrayfun(@(i) threshold_m(cellfun(@(x) uni_dprime_cov(x, Xr, G.s0, sm, 'cov', 60), X(i, :)), H.mdb), 1:numel(H.fm));
            r.(parts{p}) = struct('fm', H.fm, 'thr', th, 'data', H.data, 'rms', sqrt(mean((th - H.data) .^ 2)));
        end
        fprintf('v%d %-34s cap %d | fit %.2f | SR %.1f  D400 %.1f  D50 %.1f\n', v, lab{v}, cap, r.fit_rms, r.sr.rms, r.d400.rms, r.d50.rms); fflush(stdout);
        out{end+1} = r; %#ok<SAGROW>
    end
end
fid = fopen(fullfile(here, 'results', 'v15_heldout.json'), 'w'); fprintf(fid, '%s', jsonencode(out)); fclose(fid);
