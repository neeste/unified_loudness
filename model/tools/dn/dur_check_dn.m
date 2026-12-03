% dur_check: Buus et al. (1999) and Florentine et al. (1996) loudness-versus-duration checks for the
% NEA maximum taken over smoothed channels (tm s; 0 = default instantaneous max) with w0. Long-term
% read-out (tauL, p) refit on the same grid as run_v3_duration_fit.
here = '/tmp/ul'; addpath(fullfile(here, 'unified')); addpath(fullfile(here, 'src')); addpath('/tmp/work/dn'); V = uni_v2_setup(here);
P = V.P; P.mod_cfs = []; Lg = -10:1:130; rmp = 0.00667; a0 = exp(-1 / (P.tau0 * 4000));
z = linspace(ul_hz2erbrate(100), ul_hz2erbrate(10000), 60); ZD = abs(z(:) - z(:).'); ntime = @(x) dur_ntime_dn(x, Lg, V, P, a0, q, ZD);
pad = @(x) x(1:8*floor(numel(x)/8));
D = V.D.buus99; fr = [500 1000 4000]; durs = [2*rmp, 0.195 + 2*rmp]; NB = cell(3, 2);
for f = 1:3, for d = 1:2
    x = uni_stim('tone', V.FS, durs(d), 0.3, fr(f), rmp); NB{f, d} = ntime(pad([x, zeros(1, round((0.8 - durs(d)) * V.FS))]));
end, end
F = V.D.flor96; fd = [0.005 0.030 0.200]; NF = cell(1, 3);
for d = 1:3
    dur = max(fd(d) - rmp, 0) + 2*rmp; if fd(d) < rmp, dur = 2*rmp; end
    x = uni_stim('tone', V.FS, dur, 0.3, 1000, rmp); NF{d} = ntime(pad([x, zeros(1, round((0.8 - dur) * V.FS))]));
end
tg = [0.010 0.020 0.030 0.050 0.075 0.100 0.150 0.200 0.300]; pg = [1 1.5 2 2.5 3 4 5 6];
EB = nan(numel(tg), numel(pg)); EF = EB;
for it = 1:numel(tg), a = exp(-1 / (tg(it) * 4000)); for ip = 1:numel(pg), p = pg(ip);
    PK = @(M) max(filter(1 - a, [1, -a], M .^ p, [], 2), [], 2).' .^ (1/p);
    dl = zeros(3, numel(D.L));
    for f = 1:3
        k1 = PK(NB{f, 1}); k2 = PK(NB{f, 2}); n200 = ul_np_interp(D.L, Lg, k2);
        dl(f, :) = ul_np_interp(n200, cummax(k1) + linspace(0, 1e-9, numel(Lg)), Lg) - D.L;
    end
    EB(it, ip) = sqrt(mean((mean(dl, 1) - D.delta) .^ 2));
    pk = cell2mat(cellfun(PK, NF, 'UniformOutput', false).');
    inv = @(d, n) ul_np_interp(n, cummax(pk(d, :)) + linspace(0, 1e-9, numel(Lg)), Lg);
    m1 = F.L530 - arrayfun(@(L) inv(2, ul_np_interp(L, Lg, pk(1, :))), F.L530);
    m2 = F.L30200 - arrayfun(@(L) inv(3, ul_np_interp(L, Lg, pk(2, :))), F.L30200);
    EF(it, ip) = sqrt(mean([(m1 - F.d530) .^ 2, (m2 - F.d30200) .^ 2]));
end, end
[eb, k] = min(EB(:)); [it, ip] = ind2sub(size(EB), k);
EJ = sqrt((EB .^ 2 + EF .^ 2) / 2); [ej, kj] = min(EJ(:)); [jt, jp] = ind2sub(size(EJ), kj);
fprintf('DN q %.3f %.2f %.3f | Buus best %.2f (tauL %g p %g; Florentine there %.2f) | joint best %.2f (Buus %.2f, Florentine %.2f; tauL %g p %g)\n', ...
    q(1), q(2), q(3), eb, tg(it), pg(ip), EF(it, ip), ej, EB(jt, jp), EF(jt, jp), tg(jt), pg(jp));
