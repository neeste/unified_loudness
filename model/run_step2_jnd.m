%RUN_STEP2_JND  Validation step 2: intensity JNDs versus level from one sigma_0.
%   500-ms 1-kHz tone and 500-ms broadband noise (0.1 to 8 kHz, 10 tokens),
%   10-ms ramps. Loudness = peak of NEA-pooled short-term loudness with the
%   step 0/1 provisional tau0 and its w0. Decision on ln N0 with internal
%   noise sigma_0 (natural-log units); JND = level change giving d' = 1,
%   i.e. Delta L = sigma_0 / (d ln N0 / dL). sigma_0 is fitted to the
%   reference values below; the level dependence is a prediction.
%   Reference values are approximate summaries, not project data:
%     tone: Jesteadt, Wier and Green (1977) fit, dI/I = 0.463 (I/I0)^-0.072,
%           sensation level taken as SPL - 5 dB at 1 kHz;
%     broadband noise: Weber's law, about 0.5 dB above 30 dB SL (Miller 1947).
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src')); addpath(fullfile(here, 'unified'));
J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
S0 = jsondecode(fileread(fullfile(here, 'results', 'step0_cls_gate.json')));
if ~exist('tau0', 'var'), tau0 = 0.200; end
sel = find(abs([S0.tau0] - tau0) < 1e-9 & strcmp({S0.read}, 'max'), 1);
P = uni_params('tau0', tau0, 'w0', S0(sel).w0);
FS = 32000;
z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60); cfs = ul_erbrate2hz(z); dz = z(2) - z(1);
uc = min(max(log10(cfs / 1000), log10(0.25)), log10(4));
pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', cfs, uc);
Lg = 10:2:100; h = 0.5;
FB = [];
[et, FB] = uni_fb(uni_stim('tone', FS, 0.5, 0.2, 1000, 0.01), FB);
Nt_lo = uni_loudness_peak(et, Lg, pt, cfs, dz, P); Nt_hi = uni_loudness_peak(et, Lg + h, pt, cfs, dz, P);
Nn_lo = zeros(size(Lg)); Nn_hi = Nn_lo; ntok = 10;
for tok = 1:ntok
    [en, FB] = uni_fb(uni_stim('noise', FS, 0.5, 0.2, 100, 8000, 0.01, 100 + tok), FB);
    Nn_lo = Nn_lo + uni_loudness_peak(en, Lg, pt, cfs, dz, P) / ntok;
    Nn_hi = Nn_hi + uni_loudness_peak(en, Lg + h, pt, cfs, dz, P) / ntok;
end
slope_t = (log(Nt_hi) - log(Nt_lo)) / h;     % d ln N / dL  (per dB)
slope_n = (log(Nn_hi) - log(Nn_lo)) / h;
SL = Lg - 5;
ref_t = 10 * log10(1 + 0.463 * (10 .^ (SL / 10)) .^ (-0.072));
ref_n = 0.5 * ones(size(Lg));
use_t = SL >= 10 & Lg <= 90; use_n = Lg >= 40 & Lg <= 90;
% Least squares in log(Delta L): sigma_0 enters as a common factor
r = [log(ref_t(use_t)) - log(1 ./ slope_t(use_t)), log(ref_n(use_n)) - log(1 ./ slope_n(use_n))];
sigma0 = exp(mean(r));
dl_t = sigma0 ./ slope_t; dl_n = sigma0 ./ slope_n;
fprintf('\nStep 2: intensity JNDs (tau0 = %.0f ms, w0 = %.3f), fitted sigma_0 = %.4f (ln units)\n', 1000*tau0, P.w0, sigma0);
fprintf('%6s | %8s %8s | %8s %8s\n', 'dB SPL', 'tone', 'ref', 'noise', 'ref');
for i = 1:5:numel(Lg)
    fprintf('%6.0f | %8.2f %8.2f | %8.2f %8.2f\n', Lg(i), dl_t(i), ref_t(i), dl_n(i), ref_n(i));
end
e_t = sqrt(mean((dl_t(use_t) - ref_t(use_t)) .^ 2)); e_n = sqrt(mean((dl_n(use_n) - ref_n(use_n)) .^ 2));
fprintf('RMS error: tone %.2f dB, noise %.2f dB\n', e_t, e_n);
fprintf('Tone JND ratio 80 dB / 40 dB SPL: model %.2f, reference %.2f (near miss: < 1)\n', ...
    dl_t(Lg == 80) / dl_t(Lg == 40), ref_t(Lg == 80) / ref_t(Lg == 40));
fprintf('Noise JND ratio 80 dB / 40 dB SPL: model %.2f, reference 1.00 (Weber''s law)\n', dl_n(Lg == 80) / dl_n(Lg == 40));
res = struct('tau0', tau0, 'w0', P.w0, 'sigma0', sigma0, 'L', Lg, 'jnd_tone', dl_t, 'ref_tone', ref_t, ...
    'jnd_noise', dl_n, 'ref_noise', ref_n, 'rms_tone', e_t, 'rms_noise', e_n);
fid = fopen(fullfile(here, 'results', 'step2_jnd.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);

% ---------------------------------------------------------------------------
% Post hoc variant (added after the log-noise rule failed): Poisson-like
% internal noise, variance proportional to N0, so d' = dN / (k sqrt(N0)) and
% Delta L = k / (sqrt(N0) * d ln N0 / dL). Still one parameter (k).
% ---------------------------------------------------------------------------
Nt = sqrt(Nt_lo .* Nt_hi); Nn = sqrt(Nn_lo .* Nn_hi);
gt = 1 ./ (sqrt(Nt) .* slope_t); gn = 1 ./ (sqrt(Nn) .* slope_n);
r2 = [log(ref_t(use_t)) - log(gt(use_t)), log(ref_n(use_n)) - log(gn(use_n))];
kp = exp(mean(r2));
pt_t = kp * gt; pt_n = kp * gn;
fprintf('\nPost hoc Poisson-like noise (variance ~ N0), k = %.4g\n', kp);
fprintf('%6s | %8s %8s | %8s %8s\n', 'dB SPL', 'tone', 'ref', 'noise', 'ref');
for i = 1:5:numel(Lg)
    fprintf('%6.0f | %8.2f %8.2f | %8.2f %8.2f\n', Lg(i), pt_t(i), ref_t(i), pt_n(i), ref_n(i));
end
fprintf('RMS error: tone %.2f dB, noise %.2f dB; tone ratio 80/40 dB: %.2f; noise ratio 80/40: %.2f\n', ...
    sqrt(mean((pt_t(use_t) - ref_t(use_t)) .^ 2)), sqrt(mean((pt_n(use_n) - ref_n(use_n)) .^ 2)), ...
    pt_t(Lg == 80) / pt_t(Lg == 40), pt_n(Lg == 80) / pt_n(Lg == 40));
res.poisson = struct('k', kp, 'jnd_tone', pt_t, 'jnd_noise', pt_n);
fid = fopen(fullfile(here, 'results', 'step2_jnd.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);

% ---------------------------------------------------------------------------
% Profile variant (unpooled): independent noise in each CF channel, d'^2
% summed over CF. Both noise rules, each with one fitted constant.
% Channels with peak rate below 1e-3 of the maximum are ignored.
% ---------------------------------------------------------------------------
At_lo = uni_profile_peak(et, Lg, pt, cfs, P); At_hi = uni_profile_peak(et, Lg + h, pt, cfs, P);
An_lo = 0; An_hi = 0;
for tok = 1:ntok
    [en, FB] = uni_fb(uni_stim('noise', FS, 0.5, 0.2, 100, 8000, 0.01, 100 + tok), FB);
    An_lo = An_lo + uni_profile_peak(en, Lg, pt, cfs, P) / ntok;
    An_hi = An_hi + uni_profile_peak(en, Lg + h, pt, cfs, P) / ntok;
end
fprintf('\nProfile variant (per-CF channels, d''^2 summed over CF)\n');
for rule = {'log', 'poisson'}
    gt = prof_g(At_lo, At_hi, h, rule{1}); gn = prof_g(An_lo, An_hi, h, rule{1});
    rr = [log(ref_t(use_t)) - log(gt(use_t)), log(ref_n(use_n)) - log(gn(use_n))];
    kk = exp(mean(rr)); qt = kk * gt; qn = kk * gn;
    fprintf('  %-7s noise: tone JND %s | noise JND %s (at 20, 40, 60, 80, 100 dB SPL)\n', rule{1}, ...
        sprintf('%.2f ', qt(ismember(Lg, [20 40 60 80 100]))), sprintf('%.2f ', qn(ismember(Lg, [20 40 60 80 100]))));
    fprintf('          tone ratio 80/40 %.2f (ref 0.54), noise ratio 80/40 %.2f (ref 1.00)\n', ...
        qt(Lg == 80) / qt(Lg == 40), qn(Lg == 80) / qn(Lg == 40));
    res.(['profile_' rule{1}]) = struct('k', kk, 'jnd_tone', qt, 'jnd_noise', qn);
end
fid = fopen(fullfile(here, 'results', 'step2_jnd.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
