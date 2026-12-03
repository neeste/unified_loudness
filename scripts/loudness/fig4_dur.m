q = [2.117 3.51 0.592];
% dur_check: Buus et al. (1999) and Florentine et al. (1996) loudness-versus-duration checks for the
% NEA maximum taken over smoothed channels (tm s; 0 = default instantaneous max) with w0. Long-term
% read-out (tauL, p) refit on the same grid as run_v3_duration_fit.
here = ul_root(); V = uni_v2_setup(here);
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
a = exp(-1 / (0.15 * 4000)); p = 3; PK = @(M) max(filter(1 - a, [1, -a], M .^ p, [], 2), [], 2).' .^ (1/p);
dl = zeros(3, numel(D.L));
for f = 1:3, k1 = PK(NB{f, 1}); k2 = PK(NB{f, 2}); n200 = ul_np_interp(D.L, Lg, k2); dl(f, :) = ul_np_interp(n200, cummax(k1) + linspace(0, 1e-9, numel(Lg)), Lg) - D.L; end
pk = cell2mat(cellfun(PK, NF, 'UniformOutput', false).');
inv = @(d, n) ul_np_interp(n, cummax(pk(d, :)) + linspace(0, 1e-9, numel(Lg)), Lg);
m1 = F.L530 - arrayfun(@(L) inv(2, ul_np_interp(L, Lg, pk(1, :))), F.L530);
m2 = F.L30200 - arrayfun(@(L) inv(3, ul_np_interp(L, Lg, pk(2, :))), F.L30200);
R = struct('buus_L', D.L, 'buus_data', D.delta, 'buus_model', mean(dl, 1), 'flor_L530', F.L530, 'flor_d530', F.d530, 'flor_m530', m1, 'flor_L30200', F.L30200, 'flor_d30200', F.d30200, 'flor_m30200', m2, 'tauL', 0.15, 'q', 3);
R.rms_buus = sqrt(mean((R.buus_model - R.buus_data) .^ 2)); R.rms_flor = sqrt(mean([(m1 - F.d530) .^ 2, (m2 - F.d30200) .^ 2]));
fid = fopen([ul_work() '/fig/fig4_duration.json'], 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid); disp(R)
