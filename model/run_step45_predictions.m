%RUN_STEP45_PREDICTIONS  Steps 4 and 5: predictions with all parameters fixed (no refit).
%   Step 4: TMTFs on narrowband-noise carriers centred at 5 kHz, bandwidths
%   3, 31 and 314 Hz (after Dau et al. 1997a), 65 dB SPL, 500 ms.
%   Step 5: modulation masking pattern. Signal: 16-Hz SAM on a broadband
%   noise carrier (0.1 to 8 kHz). Masker: a half-octave band of Gaussian
%   noise in the envelope domain, RMS depth 0.25, centred at 2 to 128 Hz,
%   imposed on the same carrier (after Houtgast 1989; Ewert and Dau 2000).
%   Pass criteria from the plan: step 4, the carrier-bandwidth dependence of
%   the TMTF shape; step 5, a peak at the signal rate and roughly Q = 1
%   tuning. Both variants (pooled NEA and profile) are reported.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src')); addpath(fullfile(here, 'unified'));
J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
S0 = jsondecode(fileread(fullfile(here, 'results', 'step0_cls_gate.json')));
S2 = jsondecode(fileread(fullfile(here, 'results', 'step2_jnd.json')));
S3 = jsondecode(fileread(fullfile(here, 'results', 'step3_tmtf.json')));
if ~exist('tau0', 'var'), tau0 = 0.200; end
if ~exist('ntok', 'var'), ntok = 16; end
sel = find(abs([S0.tau0] - tau0) < 1e-9 & strcmp({S0.read}, 'max'), 1);
P = uni_params('tau0', tau0, 'w0', S0(sel).w0, 'wm', S0(sel).w0);
sigma0 = S2.sigma0;
FS = 32000; dur = 0.5; win = [0.1 0.5]; Lspl = 65;
z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60); cfs = ul_erbrate2hz(z); dz = z(2) - z(1);
uc = min(max(log10(cfs / 1000), log10(0.25)), log10(4));
pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', cfs, uc);
ramped = @(x) apply_ramp(x, FS, 0.01);
mdb = -40:3:-1;
res = struct();

% ----------------------------- Step 4 ---------------------------------------
fms = [3 5 10 20 50 100];
bws = [3 31 314];
fprintf('\nStep 4: narrowband-carrier TMTFs (5 kHz, 65 dB SPL)\n');
for ib = 1:numel(bws)
    bw = bws(ib);
    car = @(tok) uni_stim('noise', FS, dur, 0.1, 5000 - bw/2, 5000 + bw/2, 0, 7000 + 100*ib + tok);
    Sr = uni_am_stats(@(tok) ramped(car(tok)), Lspl, ntok, pt, cfs, dz, P, win);
    St = cell(numel(fms), numel(mdb));
    for i = 1:numel(fms)
        for j = 1:numel(mdb)
            m = 10 ^ (mdb(j) / 20);
            St{i, j} = uni_am_stats(@(tok) ramped(uni_stim('sam', FS, dur, 0.1, car(tok), fms(i), m, 0)), ...
                Lspl, ntok, pt, cfs, dz, P, win);
        end
    end
    for variant = {'pooled', 'profile'}
        v = variant{1}; sm = S3.(v).sigma_m;
        th = arrayfun(@(i) threshold_m(cellfun(@(S) uni_dprime_stats(S, Sr, sigma0, sm, 'detect', v), St(i, :)), mdb), 1:numel(fms));
        res.step4.(v).(sprintf('bw%d', bw)) = th;
        fprintf('  bw %3d Hz, %-7s: %s  (fm = %s Hz)\n', bw, v, sprintf('%6.1f ', th), mat2str(fms));
    end
end

% ----------------------------- Step 5 ---------------------------------------
fsig = 16; msig_db = mdb; mcs = [0 2 4 8 16 32 64 128];
fprintf('\nStep 5: modulation masking pattern, 16-Hz signal, half-octave masker bands (RMS depth 0.25)\n');
car = @(tok) uni_stim('noise', FS, dur, 0.1, 100, 8000, 0, 9000 + tok);
n = round(dur * FS); tt = (0:n-1) / FS;
pat = struct('pooled', zeros(size(mcs)), 'profile', zeros(size(mcs)));
for ic = 1:numel(mcs)
    mk_env = @(tok) masker_env(mcs(ic), n, FS, 0.25, 11000 + 37*ic + tok);
    mk_ref = @(tok) ramped(pad_to(car(tok) .* [mk_env(tok), ones(1, numel(car(tok)) - n)], 8));
    Sr = uni_am_stats(mk_ref, Lspl, ntok, pt, cfs, dz, P, win);
    St = cell(1, numel(msig_db));
    for j = 1:numel(msig_db)
        m = 10 ^ (msig_db(j) / 20);
        mk = @(tok) ramped(pad_to(car(tok) .* [mk_env(tok) + m * sin(2*pi*fsig*tt), ones(1, numel(car(tok)) - n)], 8));
        St{j} = uni_am_stats(mk, Lspl, ntok, pt, cfs, dz, P, win);
    end
    for variant = {'pooled', 'profile'}
        v = variant{1}; sm = S3.(v).sigma_m;
        pat.(v)(ic) = threshold_m(cellfun(@(S) uni_dprime_stats(S, Sr, sigma0, sm, 'detect', v), St), msig_db);
    end
    fprintf('  masker centre %3d Hz: pooled %6.1f dB, profile %6.1f dB\n', mcs(ic), pat.pooled(ic), pat.profile(ic));
end
res.step5 = struct('masker_cf', mcs, 'pooled', pat.pooled, 'profile', pat.profile);
fprintf('(masker centre 0 = no masker)\n');
fid = fopen(fullfile(here, 'results', 'step45_predictions.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
