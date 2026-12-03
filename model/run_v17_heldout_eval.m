%RUN_V17_HELDOUT_EVAL  Held-out predictions (no refit) for the v17 variants (4-Hz skirt), profile DV, each with its
%   own best-fit (c, Aint, sigma_m) from results/v17_<v>_fit_grid.mat. Writes results/v17_heldout.json.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); addpath(fullfile(here, 'src'));
V = uni_v2_setup(here); [~, lab] = v17_variants(V.P); parts = {'sr', 'd400', 'd50'}; out = {};
for v = 1:3
    for cap = 0
        f = fullfile(here, 'results', sprintf('v17_%d%s_fit_grid.mat', v, repmat('_cap128', 1, cap)));
        if ~exist(f, 'file'), continue; end
        G = load(f); obj = mean(G.E, 4); [m, k] = min(obj(:)); [ic, ia, is] = ind2sub(size(obj), k);
        c = G.cg(ic); Ai = G.Aig(ia); sm = G.smg(is); r = struct('v', v, 'label', lab{v}, 'cap128', cap, 'fit_rms', sqrt(m), 'c', c, 'Aint', Ai, 'sigma_m', sm);
        for p = 1:3
            H = load(fullfile(here, 'results', sprintf('v17_%d_heldout_%s.mat', v, parts{p})));
            J = size(H.Sref.Aseg, 3); if cap, J = 6; end; fms = 4 * 2 .^ (0:J-1);
            F = @(S) uni_feat_cyc(setfield(S, 'Aseg', S.Aseg(:, :, 1:J, :)), Ai, c, fms, H.seg);
            Xr = F(H.Sref); X = cellfun(F, H.St, 'UniformOutput', false);
            th = arrayfun(@(i) threshold_m(cellfun(@(x) uni_dprime_cov(x, Xr, G.s0, sm, 'cov', 60), X(i, :)), H.mdb), 1:numel(H.fm));
            r.(parts{p}) = struct('fm', H.fm, 'thr', th, 'data', H.data, 'rms', sqrt(mean((th - H.data) .^ 2)));
        end
        E = sqrt(squeeze(G.E(ic, ia, is, :))).'; t3 = G.T{ic, ia, is}.step3;
        fprintf('v%d %-20s | fit %.2f (Viem %.1f, 4 Hz %.1f) | SR %.1f  D400 %.1f  D50 %.1f | D400 2.5 Hz %.1f, SR 8 Hz %.1f\n', v, lab{v}, r.fit_rms, E(1), t3(1), r.sr.rms, r.d400.rms, r.d50.rms, r.d400.thr(1), r.sr.thr(1)); fflush(stdout);
        out{end+1} = r; %#ok<SAGROW>
    end
end
fid = fopen(fullfile(here, 'results', 'v17_heldout.json'), 'w'); fprintf(fid, '%s', jsonencode(out)); fclose(fid);
