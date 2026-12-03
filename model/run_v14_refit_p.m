%RUN_V14_REFIT_P  Refit the v14 long-term read-out from the cache with a wider p grid (p = Inf is the
%   peak of LP_tauL(N)); prints the best RMS for each p.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
D = V.D.tin_dur; nd = numel(D.dur_ms); load(fullfile(here, 'results', 'v14_tin_cache.mat'));
tg = [0.005 0.01 0.02 0.03 0.05 0.075 0.1 0.15 0.2 0.3 0.5]; pg = [1 2 3 4 6 8 12 16 24 Inf]; sg = exp(linspace(log(0.002), log(1), 25));
best = struct('e', Inf); bp = inf(size(pg)); bt = zeros(size(pg));
for it = 1:numel(tg)
    a = exp(-1 / (tg(it) * 4000));
    for ip = 1:numel(pg)
        p = pg(ip);
        if isinf(p), pk = @(N) log(max(filter(1 - a, [1, -a], N)));
        else, pk = @(N) log(max(filter(1 - a, [1, -a], N .^ p)) ^ (1/p)); end
        r0 = cellfun(pk, N0); R = cellfun(pk, NT); mr = mean(r0); vr = var(r0); ms = mean(R, 3); vs = var(R, 0, 3);
        for is = 1:numel(sg)
            dp = (ms - mr) ./ sqrt(sg(is)^2 + (vs + vr) / 2);
            th = arrayfun(@(i) threshold_m(dp(i, :), Lg), 1:nd); e = sqrt(mean((th - D.thr) .^ 2));
            if e < bp(ip), bp(ip) = e; bt(ip) = tg(it); end
            if e < best.e, best = struct('e', e, 'tauL', tg(it), 'p', p, 'sigmaL', sg(is), 'thr', th); end
        end
    end
end
for ip = 1:numel(pg), fprintf('p %5g: RMS %.2f dB at tauL %.0f ms\n', pg(ip), bp(ip), 1000*bt(ip)); end
fprintf('best: tauL %.0f ms, p %g, sigmaL %.4f, RMS %.2f\n  model %s\n  data  %s\n', 1000*best.tauL, best.p, best.sigmaL, best.e, sprintf('%6.1f', best.thr), sprintf('%6.1f', D.thr));
fid = fopen(fullfile(here, 'results', 'v14_duration_tin_p.json'), 'w'); fprintf(fid, '%s', jsonencode(struct('best', best, 'pg', pg, 'rms', bp, 'tau', bt))); fclose(fid);
