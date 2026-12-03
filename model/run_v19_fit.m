%RUN_V19_FIT  Multiple-looks decision; otherwise as run_v11_fit. obs = 'chan' (default): per-channel observer,
%   looks as covariance samples (uni_looks_prep / uni_looks_dprime); obs = 'joint': all looks in one
%   vector, one row per token (uni_feat_looks, uni_wb_prep / uni_wb_dprime; perseg selects noise per segment);
%   obs = 'shr': joint vector with shrinkage covariance (uni_shr_prep / uni_shr_dprime; lam, gam).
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
if ~exist('obs', 'var'), obs = 'chan'; end
ndc = 60; out = [tag '_looks_fit_grid.mat']; if exist('perseg', 'var') && ~perseg, out = [tag '_looks_perlook_fit_grid.mat']; end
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
        else, F = @(S) uni_feat_looks(trim(S), Ai, c, fms, 0.05); end
        if ~exist('perseg', 'var'), perseg = true; end
        if perseg, SC = @(S) uni_looks_scale(trim(S), c, fms, 0.05); else, SC = @(S) []; end
        if strcmp(obs, 'shr')
            if ~exist('gam', 'var'), gam = 1; end; if ~exist('lam', 'var'), lam = 0.5; end
            out = sprintf('%s_looks_shr_l%g_g%g_fit_grid.mat', tag, lam, gam);
            P = @(S, R) uni_shr_prep(trim(S), trim(R), Ai, c, fms, 0.05); DP = @(Q, sm) uni_shr_dprime(Q, s0, sm, lam, gam);
            Q3 = cellfun(@(S) P(S, C3.Sref), C3.St, 'UniformOutput', false);
            Q4 = cell(size(C4.St));
            for ib = 1:3, for i = 1:size(C4.St, 2), for j = 1:size(C4.St, 3)
                Q4{ib, i, j} = P(C4.St{ib, i, j}, C4.Sref{ib});
            end, end, end
            Q5u = cellfun(@(S) P(S, C5.Su), C5.Stu, 'UniformOutput', false);
            Q5m = cellfun(@(S) P(S, C5.Sm), C5.Stm, 'UniformOutput', false);
        elseif strcmp(obs, 'chan')
            out = sprintf('%s_looks_chan_g%g_fit_grid.mat', tag, gam);
            P = @(S, R) uni_looks_prep(trim(S), trim(R), Ai, c, fms, 0.05); if ~exist('gam', 'var'), gam = 1; end; DP = @(Q, sm) uni_looks_dprime(Q, s0, sm, gam);
            Q3 = cellfun(@(S) P(S, C3.Sref), C3.St, 'UniformOutput', false);
            Q4 = cell(size(C4.St));
            for ib = 1:3, for i = 1:size(C4.St, 2), for j = 1:size(C4.St, 3)
                Q4{ib, i, j} = P(C4.St{ib, i, j}, C4.Sref{ib});
            end, end, end
            Q5u = cellfun(@(S) P(S, C5.Su), C5.Stu, 'UniformOutput', false);
            Q5m = cellfun(@(S) P(S, C5.Sm), C5.Stm, 'UniformOutput', false);
        else
            DP = @(Q, sm) uni_wb_dprime(Q, s0, sm);
            X3r = F(C3.Sref); X4r = cellfun(F, C4.Sref, 'UniformOutput', false); X5u = F(C5.Su); X5m = F(C5.Sm);
            Q3 = cellfun(@(S) uni_wb_prep(F(S), X3r, ndc, SC(S)), C3.St, 'UniformOutput', false);
            Q4 = cell(size(C4.St));
            for ib = 1:3, for i = 1:size(C4.St, 2), for j = 1:size(C4.St, 3)
                Q4{ib, i, j} = uni_wb_prep(F(C4.St{ib, i, j}), X4r{ib}, ndc, SC(C4.St{ib, i, j}));
            end, end, end
            Q5u = cellfun(@(S) uni_wb_prep(F(S), X5u, ndc, SC(S)), C5.Stu, 'UniformOutput', false);
            Q5m = cellfun(@(S) uni_wb_prep(F(S), X5m, ndc, SC(S)), C5.Stm, 'UniformOutput', false);
        end
        for is = 1:numel(smg)
            sm = smg(is);
            th = @(Qc, mdb) threshold_m(cellfun(@(Q) DP(Q, sm), Qc), mdb);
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
