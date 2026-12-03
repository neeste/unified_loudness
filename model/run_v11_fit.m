%RUN_V11_FIT  As run_v6_fit, with precomputed covariances (fast for many tokens). Covariance decision, per-channel window of about c cycles, on the caches named by tag
%   ('v6': linear MFB with highpass at fm/2; 'v7': SFIE-like IC stages). Stores the full
%   error array over (c, Aint, sigma_m, data set) so constrained fits can be read off
%   afterwards (e.g. sigma_m pinned, or the Aint-sigma_m ridge). Options: Jmax (channel cap);
%   fL, nL: internal noise growing below fL, sigma_m,j = sigma_m sqrt(1 + (fL/fm_j)^nL).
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
D3 = V.D.viemeister; D4 = V.D.dau97a_nb; D5 = V.D.dau97a_fig9; J = size(C3.Sref.Aseg, 3); fms = 4 * 2 .^ (0:J-1);   % channels from the cache (4, 8, ... Hz)
if ~exist('fL', 'var'), fL = 0; end; if ~exist('nL', 'var'), nL = 4; end
if fL > 0, out = strrep(out, '_fit_grid', sprintf('_fL%g_fit_grid', fL)); end
trim = @(S) S;                     % Jmax: keep only the first Jmax channels (e.g. 6 = 128-Hz cap)
if exist('Jmax', 'var') && Jmax < J
    fms = fms(1:Jmax); trim = @(S) setfield(S, 'Aseg', S.Aseg(:, :, 1:Jmax, :)); out = strrep(out, '_fit_grid', sprintf('_cap%d_fit_grid', fms(end)));
end
if ~exist('cg', 'var'), cg = [1 2 4]; end
if ~exist('Aig', 'var'), Aig = [0, 10 .^ (-3:0.5:0)]; end
if ~exist('smg', 'var'), smg = exp(linspace(log(0.01), log(3), 16)); end
E = nan(numel(cg), numel(Aig), numel(smg), 5); T = cell(numel(cg), numel(Aig), numel(smg));
for ic = 1:numel(cg)
    for ia = 1:numel(Aig)
        Ai = Aig(ia); c = cg(ic);
        if pooled, F = @(S) uni_feat_pooled(trim(S), Ai, c, fms, 0.05, V.dz, V.P.w0, V.P.wm);
        else, F = @(S) uni_feat_cyc(trim(S), Ai, c, fms, 0.05); end
        X3r = F(C3.Sref); X4r = cellfun(F, C4.Sref, 'UniformOutput', false); X5u = F(C5.Su); X5m = F(C5.Sm);
        Q3 = cellfun(@(S) uni_cov_prep(F(S), X3r, ndc), C3.St, 'UniformOutput', false);
        Q4 = cell(size(C4.St));
        for ib = 1:3, for i = 1:size(C4.St, 2), for j = 1:size(C4.St, 3)
            Q4{ib, i, j} = uni_cov_prep(F(C4.St{ib, i, j}), X4r{ib}, ndc);
        end, end, end
        Q5u = cellfun(@(S) uni_cov_prep(F(S), X5u, ndc), C5.Stu, 'UniformOutput', false);
        Q5m = cellfun(@(S) uni_cov_prep(F(S), X5m, ndc), C5.Stm, 'UniformOutput', false);
        for is = 1:numel(smg)
            sm = smg(is) * sqrt(1 + (fL ./ fms) .^ nL);   % low-rate noise growth (fL = 0: none)
            th = @(Qc, mdb) threshold_m(cellfun(@(Q) uni_dprime_prep(Q, s0, sm), Qc), mdb);
            t3 = arrayfun(@(i) th(Q3(i, :), C3.mdb), 1:numel(D3.fm));
            t4 = zeros(3, numel(D4.fm));
            for ib = 1:3, t4(ib, :) = arrayfun(@(i) th(squeeze(Q4(ib, i, :)).', C4.mdb), 1:numel(D4.fm)); end
            tu = arrayfun(@(i) th(Q5u(i, :), C5.mdb), 1:numel(D5.fm));
            tm = arrayfun(@(i) th(Q5m(i, :), C5.mdb), 1:numel(D5.fm));
            E(ic, ia, is, :) = [mean((t3 - D3.thr) .^ 2), mean((t4 - D4.thr) .^ 2, 2).', mean((tm - tu - D5.mean) .^ 2)];
            T{ic, ia, is} = struct('step3', t3, 'step4', t4, 'unmasked', tu, 'masking', tm - tu);
        end
        fprintf('%s c %g Aint %.1e done\n', tag, c, Ai); fflush(stdout);
    end
end
save('-v7', fullfile(here, 'results', out), 'E', 'T', 'cg', 'Aig', 'smg', 's0');
report_fit_grid(fullfile(here, 'results', out), V);
