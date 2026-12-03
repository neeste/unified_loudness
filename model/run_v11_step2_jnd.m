%RUN_V6_STEP2_JND  Intensity JNDs (Houtsma et al. 1980) with internal-noise rules for the
%   loudness-channel profile. d'_k per dB = s_k / sigma_k, s_k = d ln A_k / dL,
%   JND = 1 / sqrt(sum_k (s_k / sigma_k)^2), all 60 CFs, no excitation mask.
%   'log'    : sigma_k = sa                              (v2 rule, without its mask)
%   'weber'  : sigma_k^2 = sb^2 s_k^2 + sa^2              (input-referred plus fixed log noise)
%   'mixed'  : sigma_k^2 = sb^2 s_k^2 + sp^2 / A_k        (input-referred plus count-like noise)
%   Fitted by least squares in log JND on all 12 points.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here); D = V.D.houtsma80;
Lg = D.L; h = 0.5; FB = [];
[et, FB] = uni_fb(uni_stim('tone', V.FS, 0.8, 0.1, 1000, 0.125), FB);
tt = (0:size(et, 2)-1) / 4000; wt = tt < 0.81;
get = @(env, L, w) uni_profile_and_pooled(env, L, V, w);
[At0, Nt0] = get(et, Lg, wt); [At1, Nt1] = get(et, Lg + h, wt);
An0 = 0; An1 = 0; Nn0 = 0; Nn1 = 0; ntok = 48;
for tok = 1:ntok
    [en, FB] = uni_fb(uni_stim('noise', V.FS, 0.5, 0.1, 100, 8000, 0.05, 30300 + tok), FB);
    tn = (0:size(en, 2)-1) / 4000; wn = tn < 0.51;
    [a0, n0] = get(en, Lg, wn); [a1, n1] = get(en, Lg + h, wn);
    An0 = An0 + a0 / ntok; An1 = An1 + a1 / ntok; Nn0 = Nn0 + n0 / ntok; Nn1 = Nn1 + n1 / ntok;
end
A0 = [At0, An0]; A1 = [At1, An1]; d = [D.tone, D.noise];
S = (log(max(A1, 1e-300)) - log(max(A0, 1e-300))) / h; Am = sqrt(A0 .* A1);
jnd = @(sig2) 1 ./ sqrt(sum(S .^ 2 ./ sig2, 1));
lg = 10 .^ (-4:0.1:2);
best = struct();
% log: closed form scale
g = jnd(ones(size(S))); k = exp(mean(log(d) - log(g))); best.log = struct('p', k, 'jnd', k * g);
% pooled loudness (single channel) with the same rules
Sp = (log([Nt1, Nn1]) - log([Nt0, Nn0])) / h; Np = sqrt([Nt0, Nn0] .* [Nt1, Nn1]);
gp = 1 ./ abs(Sp); k = exp(mean(log(d) - log(gp))); best.pooled_log = struct('p', k, 'jnd', k * gp);
e0 = Inf;
for sb = lg, for sx = lg
    p = sqrt(sb^2 * Sp .^ 2 + sx^2 ./ Np) ./ abs(Sp); e = mean((log(p) - log(d)) .^ 2);
    if e < e0, e0 = e; best.pooled_mixed = struct('p', [sb sx], 'jnd', p); end
end, end
for rule = {'weber', 'mixed'}
    r = rule{1}; e0 = Inf;
    for sb = lg
        for sx = lg
            if strcmp(r, 'weber'), s2 = sb^2 * S .^ 2 + sx^2; else, s2 = sb^2 * S .^ 2 + sx^2 ./ max(Am, 1e-300); end
            p = jnd(s2); e = mean((log(p) - log(d)) .^ 2);
            if e < e0, e0 = e; best.(r) = struct('p', [sb sx], 'jnd', p); end
        end
    end
end
fprintf('\nv11 step 2 (48 noise tokens): JND (dB) vs Houtsma 1980; levels %s dB\n', sprintf('%4d', Lg));
fprintf('%-12s %-18s | tone %s | noise %s | RMS dB\n', '', 'params', sprintf('%5.2f', D.tone), sprintf('%5.2f', D.noise));
res = struct();
for rule = {'log', 'weber', 'mixed', 'pooled_log', 'pooled_mixed'}
    b = best.(rule{1}); e = sqrt(mean((b.jnd - d) .^ 2));
    fprintf('%-12s %-18s | %s | %s | %.2f\n', rule{1}, sprintf('%.3g ', b.p), sprintf('%5.2f', b.jnd(1:6)), sprintf('%5.2f', b.jnd(7:12)), e);
    res.(rule{1}) = struct('params', b.p, 'tone', b.jnd(1:6), 'noise', b.jnd(7:12), 'rms', e);
end
save('-v7', fullfile(here, 'results', 'v11_step2_arrays.mat'), 'S', 'Am', 'Sp', 'Np', 'd');
fid = fopen(fullfile(here, 'results', 'v11_step2_jnd.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
