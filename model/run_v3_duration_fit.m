%RUN_V3_DURATION_FIT  Fit the post-NEA long-term read-out (tauL, p) to Buus et al. (1999) Fig. 8.
%   delta = L(5 ms) - L(200 ms) at equal loudness, versus the 200-ms tone SPL,
%   normal-hearing mean across 0.5, 1 and 4 kHz. Model: same three frequencies,
%   delta averaged across them. Short-term front end and CLS read-out as in
%   uni_v2_setup (unchanged). Long-term read-out: peak of (LP_tauL(N(t)^p))^(1/p).
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
D = V.D.buus99; FS = V.FS; P = V.P; P.mod_cfs = [];
fr = [500 1000 4000]; rmp = 0.00667; durs = [2*rmp, 0.195 + 2*rmp];
Lg = -10:1:130; buf = 0.8;
Nt = cell(numel(fr), 2);
for f = 1:numel(fr)
    for d = 1:2
        x = uni_stim('tone', FS, durs(d), 0.3, fr(f), rmp);
        x = [x, zeros(1, round((buf - durs(d)) * FS))]; x = x(1:8*floor(numel(x)/8));
        e = uni_fb(x, []);
        M = zeros(numel(Lg), size(e, 2) / 1);
        for il = 1:numel(Lg)
            R = uni_frontend(uni_rate(e, Lg(il), V.pt, P), 4000, V.cfs, P);
            Ns = V.dz * R.Ns; W = max(Ns ./ max(R.Mx, 1e-12), 1);
            M(il, :) = max(Ns .* W .^ (-P.w0), 0);
        end
        Nt{f, d} = M;
    end
    fprintf('freq %d cached\n', fr(f)); fflush(stdout);
end
tg = [0.010 0.020 0.030 0.050 0.075 0.100 0.150 0.200 0.300]; pg = [1 1.5 2 2.5 3 4 5 6];
err = nan(numel(tg), numel(pg)); DL = cell(numel(tg), numel(pg));
for it = 1:numel(tg)
    a = exp(-1 / (tg(it) * 4000));
    for ip = 1:numel(pg)
        p = pg(ip); dl = zeros(numel(fr), numel(D.L));
        for f = 1:numel(fr)
            pk = zeros(2, numel(Lg));
            for d = 1:2, pk(d, :) = max(filter(1 - a, [1, -a], Nt{f, d} .^ p, [], 2), [], 2).' .^ (1/p); end
            n200 = ul_np_interp(D.L, Lg, pk(2, :));
            dl(f, :) = ul_np_interp(n200, cummax(pk(1, :)) + linspace(0, 1e-9, numel(Lg)), Lg) - D.L;
        end
        DL{it, ip} = dl; err(it, ip) = sqrt(mean((mean(dl, 1) - D.delta) .^ 2));
    end
end
[emin, k] = min(err(:)); [it, ip] = ind2sub(size(err), k);
fprintf('\nRMS error (dB), rows tauL (ms), columns p = %s\n', sprintf('%6.1f', pg));
for i = 1:numel(tg), fprintf('  %4.0f  %s\n', 1000*tg(i), sprintf('%6.1f', err(i, :))); end
dl = DL{it, ip};
fprintf('\nBest: tauL = %.0f ms, p = %.1f, RMS %.2f dB\n', 1000*tg(it), pg(ip), emin);
sel = 1:5:numel(D.L);
fprintf('  L200  %s\n  data  %s\n  model %s\n', sprintf('%6.0f', D.L(sel)), sprintf('%6.1f', D.delta(sel)), sprintf('%6.1f', mean(dl(:, sel), 1)));
for f = 1:numel(fr), fprintf('  %4d Hz %s\n', fr(f), sprintf('%6.1f', dl(f, sel))); end
res = struct('tauL', tg(it), 'p', pg(ip), 'rms', emin, 'L', D.L, 'data', D.delta, 'model', mean(dl, 1), 'per_freq', dl, 'err_grid', err, 'tau_grid', tg, 'p_grid', pg);
fid = fopen(fullfile(here, 'results', 'v3_duration_fit.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
