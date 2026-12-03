%RUN_V5_CYC_FIT  Independent-channel decision with a decision window of about cyc
%   modulation cycles per channel (v5 caches). Fits Aint, sigma_m and cyc to the
%   same five data sets as run_v5_mfb_fit.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
S2 = jsondecode(fileread(fullfile(here, 'results', 'v2_step2_jnd.json')));
s0 = S2(strcmp({S2.rule}, 'profile log')).k;
C3 = load(fullfile(here, 'results', 'v5_cache_step3.mat'));
C4 = load(fullfile(here, 'results', 'v5_cache_step4.mat'));
C5 = load(fullfile(here, 'results', 'v5_cache_step5.mat'));
D3 = V.D.viemeister; D4 = V.D.dau97a_nb; D5 = V.D.dau97a_fig9;
fms = V.P.mod_cfs; seg = 0.05;
Aig = [0, 10 .^ (-4:0.5:-1)]; smg = exp(linspace(log(0.03), log(3), 14)); cg = [0.5 1 2 4 8];
best = struct('obj', Inf);
sg = @(s) [repmat(s0^2, 1, 60), repmat(s^2, 1, 60 * numel(fms))];
for cyc = cg
    for ia = 1:numel(Aig)
        Ai = Aig(ia);
        G = @(S) uni_stats_segj_s(S, Ai, cyc, fms, seg);
        R3 = G(C3.Sref); S3 = cellfun(G, C3.St, 'UniformOutput', false);
        R4 = cellfun(G, C4.Sref, 'UniformOutput', false); S4 = cellfun(G, C4.St, 'UniformOutput', false);
        R5u = G(C5.Su); R5m = G(C5.Sm);
        S5u = cellfun(G, C5.Stu, 'UniformOutput', false); S5m = cellfun(G, C5.Stm, 'UniformOutput', false);
        for is = 1:numel(smg)
            s2 = sg(smg(is));
            dpf = @(S, R) uni_dprime_indep(S, R, s2);
            th = @(Sc, R, mdb) threshold_m(cellfun(@(S) dpf(S, R), Sc), mdb);
            t3 = arrayfun(@(i) th(S3(i, :), R3, C3.mdb), 1:numel(D3.fm));
            t4 = zeros(3, numel(D4.fm));
            for ib = 1:3, t4(ib, :) = arrayfun(@(i) th(squeeze(S4(ib, i, :)).', R4{ib}, C4.mdb), 1:numel(D4.fm)); end
            tu = arrayfun(@(i) th(S5u(i, :), R5u, C5.mdb), 1:numel(D5.fm));
            tm = arrayfun(@(i) th(S5m(i, :), R5m, C5.mdb), 1:numel(D5.fm));
            mk = tm - tu;
            e = [mean((t3 - D3.thr) .^ 2), mean((t4 - D4.thr) .^ 2, 2).', mean((mk - D5.mean) .^ 2)];
            if mean(e) < best.obj
                best = struct('obj', mean(e), 'cyc', cyc, 'Aint', Ai, 'sigma_m', smg(is), 'rms', sqrt(e), 'step3', t3, 'step4', t4, 'unmasked', tu, 'masked', tm, 'masking', mk);
            end
        end
        fprintf('cyc %g Aint %.1e done (best so far %.2f dB RMS)\n', cyc, Ai, sqrt(best.obj)); fflush(stdout);
    end
end
b = best;
fprintf('\n== indep, about %g cycles per channel: Aint %.2g, sigma_m %.3f, sigma_0 %.3f, overall RMS %.2f dB\n', b.cyc, b.Aint, b.sigma_m, s0, sqrt(b.obj));
fprintf('  RMS by set (Viem, nb3, nb31, nb314, masking): %s\n', sprintf('%5.1f', b.rms));
fprintf('  step 3 model %s\n         data  %s\n', sprintf('%6.1f', b.step3), sprintf('%6.1f', D3.thr));
for ib = 1:3, fprintf('  bw %3d model %s\n         data  %s\n', D4.bw(ib), sprintf('%6.1f', b.step4(ib, :)), sprintf('%6.1f', D4.thr(ib, :))); end
fprintf('  step 5 unmasked %s\n         masking  %s\n         data     %s\n', sprintf('%6.1f', b.unmasked), sprintf('%6.1f', b.masking), sprintf('%6.1f', D5.mean));
fid = fopen(fullfile(here, 'results', 'v5_cyc_fit.json'), 'w'); fprintf(fid, '%s', jsonencode(b)); fclose(fid);

