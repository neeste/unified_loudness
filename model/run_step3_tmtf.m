%RUN_STEP3_TMTF  Validation step 3: broadband-noise TMTF, fitting sigma_m only.
%   Carrier: 500-ms flat noise 0.1 to 8 kHz at 65 dB SPL, SAM depth m,
%   level-compensated. Signal and reference statistics use the same carrier
%   tokens (paired), so the mean difference is the effect of the modulation;
%   token-to-token variability enters through the variance term, as it
%   would with a new token in each interval. Detection uses all channels
%   (stage 6, 'detect'). sigma_0 from step 2 (log rule), tau0 and w0 from
%   step 0, wm = w0 (provisional). sigma_m is fitted so that the mean
%   threshold at 4 to 16 Hz is -25 dB; the shape across fm is a prediction.
%   Reference (approximate summary of Viemeister 1979, not project data):
%   about -25 dB up to roughly 50 Hz, then falling about 3 to 4 dB/octave.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src')); addpath(fullfile(here, 'unified'));
J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
S0 = jsondecode(fileread(fullfile(here, 'results', 'step0_cls_gate.json')));
S2 = jsondecode(fileread(fullfile(here, 'results', 'step2_jnd.json')));
if ~exist('tau0', 'var'), tau0 = 0.200; end
if ~exist('ntok', 'var'), ntok = 16; end
sel = find(abs([S0.tau0] - tau0) < 1e-9 & strcmp({S0.read}, 'max'), 1);
P = uni_params('tau0', tau0, 'w0', S0(sel).w0, 'wm', S0(sel).w0);
sigma0 = S2.sigma0;
FS = 32000;
z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60); cfs = ul_erbrate2hz(z); dz = z(2) - z(1);
uc = min(max(log10(cfs / 1000), log10(0.25)), log10(4));
pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', cfs, uc);
fms = [4 8 16 32 64 128 256 512];
mdb = -40:3:-1;
Lspl = 65; dur = 0.5; win = [0.1 0.5];
carrier = @(tok) uni_stim('noise', FS, dur, 0.1, 100, 8000, 0, 5000 + tok);
ramped = @(x) apply_ramp(x, FS, 0.01);
Sr = uni_am_stats(@(tok) ramped(carrier(tok)), Lspl, ntok, pt, cfs, dz, P, win);
St = cell(numel(fms), numel(mdb));
t0 = tic;
for i = 1:numel(fms)
    for j = 1:numel(mdb)
        m = 10 ^ (mdb(j) / 20);
        mk = @(tok) ramped(uni_stim('sam', FS, dur, 0.1, carrier(tok), fms(i), m, 0));
        St{i, j} = uni_am_stats(mk, Lspl, ntok, pt, cfs, dz, P, win);
    end
    fprintf('  fm %3d Hz done (%.0f s)\n', fms(i), toc(t0));
end
thr_of = @(sm, variant, task) arrayfun(@(i) threshold_m(cellfun(@(S) uni_dprime_stats(S, Sr, sigma0, sm, task, variant), St(i, :)), mdb), 1:numel(fms));
res = struct();
for variant = {'pooled', 'profile'}
    v = variant{1};
    f = @(lsm) (mean(thr_of(exp(lsm), v, 'detect') .* [1 1 1 0 0 0 0 0]) * 8/3 + 25) ^ 2;
    lsm = fminsearch(f, log(0.5));
    sm = exp(lsm);
    th = thr_of(sm, v, 'detect');
    th0 = thr_of(sm, v, 'loudness');
    fprintf('\n%s variant: sigma_m = %.3f\n', v, sm);
    fprintf('  fm (Hz):          %s\n', sprintf('%6d ', fms));
    fprintf('  threshold (dB):   %s\n', sprintf('%6.1f ', th));
    fprintf('  loudness cue only:%s\n', sprintf('%6.1f ', th0));
    res.(v) = struct('sigma_m', sm, 'fm', fms, 'thr', th, 'thr_loudness_only', th0);
end
fprintf('\nApproximate Viemeister (1979) shape: about -25 dB to 50 Hz, then about -3 to -4 dB/octave.\n');
fprintf('(-40 means below the lowest depth tested; 0 means not reached at m = 1)\n');
fid = fopen(fullfile(here, 'results', 'step3_tmtf.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
