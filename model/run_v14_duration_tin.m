%RUN_V14_DURATION_TIN  Refit the long-term (post-NEA) duration read-out on tone-in-noise thresholds
%   versus tone duration (Jepsen et al. 2008 Fig. 4), not on loudness-duration data.
%   DV = ln of the peak of NL(t) = (LP_tauL(N(t)^p))^(1/p), N(t) = NEA-pooled short-term loudness
%   (tau0 = 5 ms, unchanged front end). z = dmean / sqrt(sigmaL^2 + token variance), threshold at d' = 1.
%   Fitted: tauL, p, sigmaL (3 parameters, 7 points). 24 noise tokens.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
D = V.D.tin_dur; FS = V.FS; Ls = 65; ntok = 24; P = V.P; P.mod_cfs = [];
n = round(0.5 * FS);
noise = @(tok) apply_ramp(uni_stim('noise', FS, 0.5, 0.05, 20, 5000, 0, 42000 + tok), FS, 0.01);
Lg = 30:2:80; nd = numel(D.dur_ms);
ntf = @(x) local_nt(x, Ls, V, P);
N0 = cell(1, ntok); NT = cell(nd, numel(Lg), ntok);
for tok = 1:ntok
    x0 = noise(tok); N0{tok} = ntf(x0);
    for i = 1:nd
        d = D.dur_ms(i) / 1000; m = round(d * FS); t0 = round((n - m) / 2);
        tone = zeros(1, numel(x0)); w = ones(1, m); nr = round(0.0025 * FS); r = 0.5 * (1 - cos(pi * (0:nr-1) / nr));
        w(1:nr) = r; w(end-nr+1:end) = fliplr(r);
        tone(t0 + (1:m)) = sqrt(2) * sin(2*pi*2000*(0:m-1)/FS) .* w;
        for il = 1:numel(Lg), NT{i, il, tok} = ntf(x0 + 10^((Lg(il) - Ls)/20) * tone); end
    end
    fprintf('token %d\n', tok); fflush(stdout);
end
save('-v7', fullfile(here, 'results', 'v14_tin_cache.mat'), 'N0', 'NT', 'Lg');
tg = [0.005 0.01 0.02 0.03 0.05 0.075 0.1 0.15 0.2 0.3]; pg = [1 1.5 2 3 4 6]; sg = exp(linspace(log(0.002), log(1), 25));
best = struct('e', Inf);
for it = 1:numel(tg)
    a = exp(-1 / (tg(it) * 4000));
    for ip = 1:numel(pg)
        p = pg(ip); pk = @(N) log(max(filter(1 - a, [1, -a], N .^ p)) ^ (1/p));
        r0 = cellfun(pk, N0); R = cellfun(pk, NT);           % nd x nL x ntok
        mr = mean(r0); vr = var(r0); ms = mean(R, 3); vs = var(R, 0, 3);
        for is = 1:numel(sg)
            dp = (ms - mr) ./ sqrt(sg(is)^2 + (vs + vr) / 2);
            th = arrayfun(@(i) threshold_m(dp(i, :), Lg), 1:nd);
            e = sqrt(mean((th - D.thr) .^ 2));
            if e < best.e, best = struct('e', e, 'tauL', tg(it), 'p', p, 'sigmaL', sg(is), 'thr', th); end
        end
    end
end
fprintf('\nLong-term read-out refitted on tone-in-noise vs duration: tauL %.0f ms, p %.1f, sigmaL %.3f, RMS %.2f dB\n', 1000*best.tauL, best.p, best.sigmaL, best.e);
fprintf('  dur (ms) %s\n  data     %s\n  model    %s\n', sprintf('%6d', D.dur_ms), sprintf('%6.1f', D.thr), sprintf('%6.1f', best.thr));
fid = fopen(fullfile(here, 'results', 'v14_duration_tin.json'), 'w'); fprintf(fid, '%s', jsonencode(best)); fclose(fid);
