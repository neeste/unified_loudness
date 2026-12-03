%RUN_V2_STEP2_JND  Intensity JNDs against Houtsma et al. (1980), one fitted constant per rule.
%   1-kHz tone, 800 ms, 125-ms ramps; broadband noise (0.1 to 8 kHz), 500 ms,
%   50-ms ramps, 10 tokens. Loudness: mean pooled short-term loudness over the
%   stimulus. Four decision rules: pooled or profile, fixed log noise or
%   variance proportional to the read-out. The noise sigma for each rule is
%   fitted (least squares in log JND) to all 12 points.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here); D = V.D.houtsma80; P = V.P;
Lg = D.L; h = 0.5; FB = [];
[et, FB] = uni_fb(uni_stim('tone', V.FS, 0.8, 0.1, 1000, 0.125), FB);
tt = (0:size(et, 2)-1) / 4000; wt = tt < 0.81;
get = @(env, L, w) uni_profile_and_pooled(env, L, V, w);
[At0, Nt0] = get(et, Lg, wt); [At1, Nt1] = get(et, Lg + h, wt);
An0 = 0; An1 = 0; Nn0 = 0; Nn1 = 0; ntok = 10;
for tok = 1:ntok
    [en, FB] = uni_fb(uni_stim('noise', V.FS, 0.5, 0.1, 100, 8000, 0.05, 300 + tok), FB);
    tn = (0:size(en, 2)-1) / 4000; wn = tn < 0.51;
    [a0, n0] = get(en, Lg, wn); [a1, n1] = get(en, Lg + h, wn);
    An0 = An0 + a0/ntok; An1 = An1 + a1/ntok; Nn0 = Nn0 + n0/ntok; Nn1 = Nn1 + n1/ntok;
end
rules = {'pooled log', 'pooled poisson', 'profile log', 'profile poisson'};
G = {1 ./ ((log(Nt1) - log(Nt0)) / h), 1 ./ ((log(Nn1) - log(Nn0)) / h); ...
     sqrt(Nt0) ./ ((Nt1 - Nt0) / h),  sqrt(Nn0) ./ ((Nn1 - Nn0) / h); ...
     prof_g(At0, At1, h, 'log'), prof_g(An0, An1, h, 'log'); ...
     prof_g(At0, At1, h, 'poisson'), prof_g(An0, An1, h, 'poisson')};
fprintf('\nv2 step 2: intensity JNDs vs Houtsma et al. (1980) [dB]\n');
fprintf('%-16s %8s | tone %s | noise %s | RMS dB\n', 'rule', 'sigma', sprintf('%5d', Lg), sprintf('%5d', Lg));
fprintf('%-16s %8s | data %s | data  %s |\n', '', '', sprintf('%5.2f', D.tone), sprintf('%5.2f', D.noise));
res = struct('rule', {}, 'k', {}, 'tone', {}, 'noise', {}, 'rms', {});
for r = 1:4
    g = [G{r, 1}, G{r, 2}]; d = [D.tone, D.noise];
    k = exp(mean(log(d) - log(g)));
    p = k * g; e = sqrt(mean((p - d) .^ 2));
    res(end+1) = struct('rule', rules{r}, 'k', k, 'tone', p(1:6), 'noise', p(7:12), 'rms', e); %#ok<SAGROW>
    fprintf('%-16s %8.4f | %s | %s | %.2f\n', rules{r}, k, sprintf('%5.2f', p(1:6)), sprintf('%5.2f', p(7:12)), e);
end
fid = fopen(fullfile(here, 'results', 'v2_step2_jnd.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
