%RUN_V2_STEP3_TMTF  Broadband TMTF against Viemeister (1979), fitting sigma_m.
%   Stimulus as replotted by Jepsen et al. (2008): Gaussian noise 1 to 6000 Hz,
%   77 dB SPL, 800 ms with 150-ms ramps, SAM without level compensation.
%   Analysis window = 500-ms steady state. sigma_0 from v2 step 2 (log rule
%   of the same variant). sigma_m fitted to all nine points (RMS error).
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
S2 = jsondecode(fileread(fullfile(here, 'results', 'v2_step2_jnd.json')));
D = V.D.viemeister; V.Lspl = 77; ntok = 16; win = [0.15 0.65];
mdb = -36:2:0; FS = V.FS;
car = @(tok) uni_stim('noise', FS, 0.8, 0.05, 1, 6000, 0, 4000 + tok);
nn = round(0.8 * FS); tt = (0:nn-1) / FS;
ref = @(tok) apply_ramp(car(tok), FS, 0.15);
sam = @(tok, fm, m) apply_ramp(pad_to([car_mod(car(tok), nn, tt, fm, m)], 8), FS, 0.15);
Sref = uni_am_stats(ref, V.Lspl, ntok, V.pt, V.cfs, V.dz, V.P, win);
St = cell(numel(D.fm), numel(mdb));
for i = 1:numel(D.fm)
    for j = 1:numel(mdb)
        St{i, j} = uni_am_stats(@(tok) sam(tok, D.fm(i), 10^(mdb(j)/20)), V.Lspl, ntok, V.pt, V.cfs, V.dz, V.P, win);
    end
    fprintf('  fm %4d done\n', D.fm(i));
end
res = struct();
names = {'pooled', 'pooled log'; 'profile', 'profile log'};
for iv = 1:2
    v = names{iv, 1}; s0 = S2(strcmp({S2.rule}, names{iv, 2})).k;
    thf = @(sm) arrayfun(@(i) threshold_m(cellfun(@(S) uni_dprime_stats(S, Sref, s0, sm, 'detect', v), St(i, :)), mdb), 1:numel(D.fm));
    sg = exp(linspace(log(0.02), log(5), 60));
    err = arrayfun(@(sm) sqrt(mean((thf(sm) - D.thr) .^ 2)), sg);
    [emin, ib] = min(err); sm = sg(ib); th = thf(sm);
    fprintf('\n%s: sigma_0 %.3f, best sigma_m %.3f, RMS error %.2f dB\n', v, s0, sm, emin);
    fprintf('  fm   %s\n  data %s\n  model%s\n', sprintf('%7d', D.fm), sprintf('%7.1f', D.thr), sprintf('%7.1f', th));
    res.(v) = struct('sigma0', s0, 'sigma_m', sm, 'rms', emin, 'fm', D.fm, 'thr', th, 'data', D.thr);
end
fid = fopen(fullfile(here, 'results', 'v2_step3_tmtf.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
