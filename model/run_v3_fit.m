%RUN_V3_FIT  Profile decision with an additive internal envelope-power floor Aint.
%   Uses the caches from run_v3_cache. sigma_0 is fixed from v2 step 2
%   (profile, log rule). sigma_m and Aint are fitted on a grid to
%   (A) Viemeister (1979) alone, and (B) Viemeister plus the Dau (1997a)
%   3-Hz-bandwidth TMTF at fm >= 20 Hz, where intrinsic fluctuations are
%   small and the floor sets threshold. All other points are predictions.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
S2 = jsondecode(fileread(fullfile(here, 'results', 'v2_step2_jnd.json')));
s0 = S2(strcmp({S2.rule}, 'profile log')).k;
C3 = load(fullfile(here, 'results', 'v3_cache_step3.mat'));
C4 = load(fullfile(here, 'results', 'v3_cache_step4.mat'));
C5 = load(fullfile(here, 'results', 'v3_cache_step5.mat'));
D3 = V.D.viemeister; D4 = V.D.dau97a_nb; D5 = V.D.dau97a_fig9;
v = 'profile';
thr_of = @(Sc, Sr, sm, Ai, mdb) threshold_m(cellfun(@(S) uni_dprime_stats(uni_stats_floor(S, Ai), Sr, s0, sm, 'detect', v), Sc), mdb);
Aig = [0, 10 .^ (-5:0.25:-1)]; smg = exp(linspace(log(0.05), log(3), 25));
% pre-apply floor to references per Aint
E = struct('A', zeros(numel(Aig), numel(smg)), 'B', zeros(numel(Aig), numel(smg)));
sel4 = D4.fm >= 20;
for ia = 1:numel(Aig)
    Ai = Aig(ia);
    R3 = uni_stats_floor(C3.Sref, Ai); R4 = uni_stats_floor(C4.Sref{1}, Ai);
    S3f = cellfun(@(S) uni_stats_floor(S, Ai), C3.St, 'UniformOutput', false);
    S4f = cellfun(@(S) uni_stats_floor(S, Ai), squeeze(C4.St(1, :, :)), 'UniformOutput', false);
    for is = 1:numel(smg)
        sm = smg(is);
        t3 = arrayfun(@(i) threshold_m(cellfun(@(S) uni_dprime_stats(S, R3, s0, sm, 'detect', v), S3f(i, :)), C3.mdb), 1:numel(D3.fm));
        t4 = arrayfun(@(i) threshold_m(cellfun(@(S) uni_dprime_stats(S, R4, s0, sm, 'detect', v), S4f(i, :)), C4.mdb), find(sel4));
        e3 = (t3 - D3.thr) .^ 2; e4 = (t4 - D4.thr(1, sel4)) .^ 2;
        E.A(ia, is) = sqrt(mean(e3)); E.B(ia, is) = sqrt(mean([e3, e4]));
    end
    fprintf('Aint %.1e done\n', Ai); fflush(stdout);
end
res = struct();
for fitname = {'A', 'B'}
    f = fitname{1}; [~, k] = min(E.(f)(:)); [ia, is] = ind2sub(size(E.(f)), k);
    Ai = Aig(ia); sm = smg(is);
    t3 = arrayfun(@(i) thr_of(C3.St(i, :), uni_stats_floor(C3.Sref, Ai), sm, Ai, C3.mdb), 1:numel(D3.fm));
    t4 = zeros(3, numel(D4.fm));
    for ib = 1:3
        R4 = uni_stats_floor(C4.Sref{ib}, Ai);
        t4(ib, :) = arrayfun(@(i) thr_of(squeeze(C4.St(ib, i, :)).', R4, sm, Ai, C4.mdb), 1:numel(D4.fm));
    end
    Ru = uni_stats_floor(C5.Su, Ai); Rm = uni_stats_floor(C5.Sm, Ai);
    tu = arrayfun(@(i) thr_of(C5.Stu(i, :), Ru, sm, Ai, C5.mdb), 1:numel(D5.fm));
    tm = arrayfun(@(i) thr_of(C5.Stm(i, :), Rm, sm, Ai, C5.mdb), 1:numel(D5.fm));
    mk = tm - tu;
    r3 = sqrt(mean((t3 - D3.thr) .^ 2)); r4 = sqrt(mean((t4 - D4.thr) .^ 2, 2)).'; r5 = sqrt(mean((mk - D5.mean) .^ 2));
    fprintf('\nFit %s: Aint = %.2g (%.1f dB re m^2/2 = 1), sigma_m = %.3f, sigma_0 = %.3f\n', f, Ai, 10*log10(max(Ai, 1e-20)), sm, s0);
    fprintf('  step 3 model %s\n         data  %s | RMS %.1f dB\n', sprintf('%6.1f', t3), sprintf('%6.1f', D3.thr), r3);
    for ib = 1:3
        fprintf('  step 4 bw %3d model %s\n                data  %s | RMS %.1f dB\n', D4.bw(ib), sprintf('%6.1f', t4(ib, :)), sprintf('%6.1f', D4.thr(ib, :)), r4(ib));
    end
    fprintf('  step 5 unmasked %s\n         masking  %s\n         data     %s | RMS %.1f dB\n', sprintf('%6.1f', tu), sprintf('%6.1f', mk), sprintf('%6.1f', D5.mean), r5);
    res.(f) = struct('Aint', Ai, 'sigma_m', sm, 'sigma0', s0, 'step3', t3, 'step4', t4, 'unmasked', tu, 'masking', mk, 'rms3', r3, 'rms4', r4, 'rms5', r5);
end
fid = fopen(fullfile(here, 'results', 'v3_fit.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
