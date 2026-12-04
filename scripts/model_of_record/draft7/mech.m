% Mechanism figure data: per-CF patterns and ID information, 1-kHz tone and broadband noise at 40 and 80 dB SPL.
% Before DN: A (lowpass rate + r), x1 = A/(1+A/Asat), x2 = w A. After DN: y1, y2 (Eq. 3 per sample, own pool).
% Information per CF and group: (d ln u / dL)^2 * u, u = window mean, for u = x (no DN) and u = y (DN).
addpath('/tmp/repro/scripts'); ul_setup_paths();
here = ul_root(); V = uni_v2_setup(here);
z = ul_hz2erbrate(V.cfs); W = exp(-0.5 * (abs(z(:) - z(:).') / 3.51) .^ 2); dz = V.dz;
G = struct('r', 0.1, 'Asat', 1.0083, 'w', 0.0050, 'p', 2.117, 's0', 3.91);
FS = 32000; h = 0.5; FB = []; a0 = exp(-1 / (V.P.tau0 * 4000));
dnx = @(x) max(x,1e-12) .* ((max(x,1e-12) + G.s0) ./ (max(dz * (W * max(x,1e-12)), 1e-12) + G.s0)) .^ (G.p - 1);
Lg = [40 80]; dur = 0.5; t0 = 0.02;
gens = {@(k) uni_stim('tone', FS, dur, 0, 1000, 0.01), @(k) uni_stim('noise', FS, dur, 0, 100, 8000, 0.01, 30300 + k)};
ntoks = [1 16]; names = {'tone', 'noise'};
for ic = 1:2
  M = struct();
  for f = {'A','X1','X2','Y1','Y2'}, M.(f{1}) = zeros(60, numel(Lg), 2, ntoks(ic)); end
  for tk = 1:ntoks(ic)
    sig = gens{ic}(tk); x0 = [zeros(1, round(t0*FS)), sig, zeros(1, round(0.1*FS))]; x0 = [x0, zeros(1, mod(-numel(x0), 8))];
    tt = (0:numel(x0)/8 - 1) / 4000; win = tt >= t0 & tt < t0 + dur + 0.005;
    for il = 1:numel(Lg), for ih = 1:2
      [e, FB] = uni_fb(10 ^ ((ih - 1) * h / 20) * x0, FB);
      s = uni_rate(e, Lg(il), V.pt, V.P); L0 = filter(1 - a0, [1, -a0], s, [], 2); L0 = L0(:, win);
      Ar = max(L0, 0) + G.r; x1 = Ar ./ (1 + Ar / G.Asat); x2 = G.w * Ar;
      M.A(:, il, ih, tk) = mean(Ar, 2); M.X1(:, il, ih, tk) = mean(x1, 2); M.X2(:, il, ih, tk) = mean(x2, 2);
      M.Y1(:, il, ih, tk) = mean(dnx(x1), 2); M.Y2(:, il, ih, tk) = mean(dnx(x2), 2);
    end, end
  end
  R.(names{ic}) = M;
end
R.cfs = V.cfs; R.L = Lg; R.h = h; R.G = G;
save('-v7', '/tmp/d6/mech.mat', 'R'); disp('saved');
