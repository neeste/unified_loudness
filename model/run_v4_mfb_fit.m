%RUN_V4_MFB_FIT  Fit the modulation decision to Viemeister (1979) and the Dau (1997a) data.
%   Uses the per-token caches of run_v3_cache. For each decision rule ('indep',
%   'cov', 'max') fits Aint (additive envelope-power floor) and sigma_m on a grid,
%   minimizing the mean of the per-data-set mean squared errors over five sets:
%   Viemeister TMTF, Dau 1997a narrowband TMTFs at 3, 31, 314 Hz, Dau 1997a Fig. 9
%   masking. sigma_0 fixed from v2 step 2. v14 periphery and front end unchanged.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
S2 = jsondecode(fileread(fullfile(here, 'results', 'v2_step2_jnd.json')));
s0 = S2(strcmp({S2.rule}, 'profile log')).k;
C3 = load(fullfile(here, 'results', 'v3_cache_step3.mat'));
C4 = load(fullfile(here, 'results', 'v3_cache_step4.mat'));
C5 = load(fullfile(here, 'results', 'v3_cache_step5.mat'));
D3 = V.D.viemeister; D4 = V.D.dau97a_nb; D5 = V.D.dau97a_fig9;
if ~exist('rules', 'var'), rules = {'indep', 'cov', 'max'}; end
Aig = [0, 10 .^ (-4:0.5:-1)]; smg = exp(linspace(log(0.03), log(3), 18));
res = struct();
for ir = 1:numel(rules)
    rule = rules{ir};
    best = struct('obj', Inf);
    for ia = 1:numel(Aig)
        Ai = Aig(ia);
        X3r = uni_feat(C3.Sref, Ai); X3 = cellfun(@(S) uni_feat(S, Ai), C3.St, 'UniformOutput', false);
        X4r = cellfun(@(S) uni_feat(S, Ai), C4.Sref, 'UniformOutput', false);
        X4 = cellfun(@(S) uni_feat(S, Ai), C4.St, 'UniformOutput', false);
        X5u = uni_feat(C5.Su, Ai); X5m = uni_feat(C5.Sm, Ai);
        X5su = cellfun(@(S) uni_feat(S, Ai), C5.Stu, 'UniformOutput', false);
        X5sm = cellfun(@(S) uni_feat(S, Ai), C5.Stm, 'UniformOutput', false);
        for is = 1:numel(smg)
            sm = smg(is);
            th = @(Xc, Xr, mdb) threshold_m(cellfun(@(X) uni_dprime_cov(X, Xr, s0, sm, rule), Xc), mdb);
            t3 = arrayfun(@(i) th(X3(i, :), X3r, C3.mdb), 1:numel(D3.fm));
            t4 = zeros(3, numel(D4.fm));
            for ib = 1:3, t4(ib, :) = arrayfun(@(i) th(squeeze(X4(ib, i, :)).', X4r{ib}, C4.mdb), 1:numel(D4.fm)); end
            tu = arrayfun(@(i) th(X5su(i, :), X5u, C5.mdb), 1:numel(D5.fm));
            tm = arrayfun(@(i) th(X5sm(i, :), X5m, C5.mdb), 1:numel(D5.fm));
            mk = tm - tu;
            e = [mean((t3 - D3.thr) .^ 2), mean((t4 - D4.thr) .^ 2, 2).', mean((mk - D5.mean) .^ 2)];
            obj = mean(e);
            if obj < best.obj
                best = struct('obj', obj, 'Aint', Ai, 'sigma_m', sm, 'rms', sqrt(e), 'step3', t3, 'step4', t4, 'unmasked', tu, 'masked', tm, 'masking', mk);
            end
        end
        fprintf('%s Aint %.1e done (best so far %.2f dB RMS)\n', rule, Ai, sqrt(best.obj)); fflush(stdout);
    end
    b = best; res.(rule) = b;
    fprintf('\n== %s: Aint %.2g, sigma_m %.3f, sigma_0 %.3f, overall RMS %.2f dB\n', rule, b.Aint, b.sigma_m, s0, sqrt(b.obj));
    fprintf('  RMS by set (Viem, nb3, nb31, nb314, masking): %s\n', sprintf('%5.1f', b.rms));
    fprintf('  step 3 model %s\n         data  %s\n', sprintf('%6.1f', b.step3), sprintf('%6.1f', D3.thr));
    for ib = 1:3, fprintf('  bw %3d model %s\n         data  %s\n', D4.bw(ib), sprintf('%6.1f', b.step4(ib, :)), sprintf('%6.1f', D4.thr(ib, :))); end
    fprintf('  step 5 unmasked %s\n         masking  %s\n         data     %s\n', sprintf('%6.1f', b.unmasked), sprintf('%6.1f', b.masking), sprintf('%6.1f', D5.mean));
    fflush(stdout);
end
fid = fopen(fullfile(here, 'results', 'v4_mfb_fit.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
