%RUN_V6_FIT  Covariance decision, per-channel window of about c cycles, on the caches named by tag
%   ('v6': linear MFB with highpass at fm/2; 'v7': SFIE-like IC stages). Stores the full
%   error array over (c, Aint, sigma_m, data set) so constrained fits can be read off
%   afterwards (e.g. sigma_m pinned, or the Aint-sigma_m ridge).
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
S2 = jsondecode(fileread(fullfile(here, 'results', 'v2_step2_jnd.json')));
s0 = S2(strcmp({S2.rule}, 'profile log')).k;
if ~exist('tag', 'var'), tag = 'v6'; end
if ~exist('pooled', 'var'), pooled = false; end
ndc = 60; out = [tag '_fit_grid.mat'];
if pooled, ndc = 1; out = [tag '_pooled_fit_grid.mat']; end
C3 = load(fullfile(here, 'results', [tag '_cache_step3.mat']));
C4 = load(fullfile(here, 'results', [tag '_cache_step4.mat']));
C5 = load(fullfile(here, 'results', [tag '_cache_step5.mat']));
D3 = V.D.viemeister; D4 = V.D.dau97a_nb; D5 = V.D.dau97a_fig9; fms = V.P.mod_cfs;
if ~exist('cg', 'var'), cg = [1 2 4]; end
if ~exist('Aig', 'var'), Aig = [0, 10 .^ (-3:0.5:0)]; end
if ~exist('smg', 'var'), smg = exp(linspace(log(0.01), log(3), 16)); end
E = nan(numel(cg), numel(Aig), numel(smg), 5); T = cell(numel(cg), numel(Aig), numel(smg));
for ic = 1:numel(cg)
    for ia = 1:numel(Aig)
        Ai = Aig(ia); c = cg(ic);
        if pooled, F = @(S) uni_feat_pooled(S, Ai, c, fms, 0.05, V.dz, V.P.w0, V.P.wm);
        else, F = @(S) uni_feat_cyc(S, Ai, c, fms, 0.05); end
        X3r = F(C3.Sref); X3 = cellfun(F, C3.St, 'UniformOutput', false);
        X4r = cellfun(F, C4.Sref, 'UniformOutput', false); X4 = cellfun(F, C4.St, 'UniformOutput', false);
        X5u = F(C5.Su); X5m = F(C5.Sm);
        X5su = cellfun(F, C5.Stu, 'UniformOutput', false); X5sm = cellfun(F, C5.Stm, 'UniformOutput', false);
        for is = 1:numel(smg)
            sm = smg(is);
            th = @(Xc, Xr, mdb) threshold_m(cellfun(@(X) uni_dprime_cov(X, Xr, s0, sm, 'cov', ndc), Xc), mdb);
            t3 = arrayfun(@(i) th(X3(i, :), X3r, C3.mdb), 1:numel(D3.fm));
            t4 = zeros(3, numel(D4.fm));
            for ib = 1:3, t4(ib, :) = arrayfun(@(i) th(squeeze(X4(ib, i, :)).', X4r{ib}, C4.mdb), 1:numel(D4.fm)); end
            tu = arrayfun(@(i) th(X5su(i, :), X5u, C5.mdb), 1:numel(D5.fm));
            tm = arrayfun(@(i) th(X5sm(i, :), X5m, C5.mdb), 1:numel(D5.fm));
            E(ic, ia, is, :) = [mean((t3 - D3.thr) .^ 2), mean((t4 - D4.thr) .^ 2, 2).', mean((tm - tu - D5.mean) .^ 2)];
            T{ic, ia, is} = struct('step3', t3, 'step4', t4, 'unmasked', tu, 'masking', tm - tu);
        end
        fprintf('%s c %g Aint %.1e done\n', tag, c, Ai); fflush(stdout);
    end
end
save('-v7', fullfile(here, 'results', out), 'E', 'T', 'cg', 'Aig', 'smg', 's0');
report_fit_grid(fullfile(here, 'results', out), V);
