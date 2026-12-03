function id_prof_ps2(Asat, w, tag)
%ID_PROF_PS  Window means of the per-sample fiber-group DN outputs (y1, y2) and of A, at L and L + h, for
%   Houtsma (tone, noise), Florentine (1-kHz tone durations) and Viemeister (950 Hz quiet, HP, LP noise).
%   Groups: Ar = A(t) + r, x1 = Ar/(1+Ar/Asat), x2 = w Ar, Eq. 3 DN per sample (own-group pool). Fixed at the
%   current default: r 0.1, Asat 1.0083, w 0.0050, p 2.117, sigma 3.51 ERB, s0 3.91.
here = ul_root(); V = uni_v2_setup(here);
z = ul_hz2erbrate(V.cfs); W = exp(-0.5 * (abs(z(:) - z(:).') / 3.51) .^ 2); dz = V.dz;
G = struct('r', 0.1, 'Asat', Asat, 'w', w, 'p', 2.117, 's0', 3.91);
FS = 32000; h = 0.5; FB = []; a0 = exp(-1 / (V.P.tau0 * 4000));
    function y = dnx(x)
        x = max(x, 1e-12); E = max(dz * (W * x), 1e-12); y = x .* ((x + G.s0) ./ (E + G.s0)) .^ (G.p - 1);
    end
    function O = run(gen, dur, Lg, mk, ntok, t0)
        O.A = zeros(60, numel(Lg), 2, ntok); O.Y1 = O.A; O.Y2 = O.A; O.Y1w = O.A; O.Y2w = O.A;
        for tk = 1:ntok
            sig = gen(tk);
            if isempty(mk)
                x0 = [zeros(1, round(t0*FS)), sig, zeros(1, round(0.1*FS))]; m = 0 * x0;
            else
                n = uni_stim('noise', FS, dur + t0 + 0.1, 0, mk{1}, mk{2}, 0.01, 50500 + tk);
                m = n * 10 ^ ((mk{3} + 10*log10(mk{2} - mk{1})) / 20);
                x0 = 0 * m; x0(round(t0*FS) + (1:numel(sig))) = sig;
            end
            x0 = [x0, zeros(1, mod(-numel(x0), 8))]; m = [m, zeros(1, numel(x0) - numel(m))];
            tt = (0:numel(x0)/8 - 1) / 4000; win = tt >= t0 & tt < t0 + dur + 0.005;
            for il = 1:numel(Lg), for ih = 1:2
                [e, FB] = uni_fb(10 ^ ((ih - 1) * h / 20) * x0 + m, FB);
                s = uni_rate(e, Lg(il), V.pt, V.P); L0 = filter(1 - a0, [1, -a0], s, [], 2); L0 = L0(:, win);
                Ar = max(L0, 0) + G.r; O.A(:, il, ih, tk) = mean(L0, 2);
                O.Y1(:, il, ih, tk) = mean(dnx(Ar ./ (1 + Ar / G.Asat)), 2); O.Y2(:, il, ih, tk) = mean(dnx(G.w * Ar), 2);
                Am = mean(Ar, 2); O.Y1w(:, il, ih, tk) = dnx(Am ./ (1 + Am / G.Asat)); O.Y2w(:, il, ih, tk) = dnx(G.w * Am);
            end, end
        end
    end
R.h = h; R.G = G; R.HL = 20:10:70;
R.ht = run(@(k) uni_stim('tone', FS, 0.8, 0, 1000, 0.125), 0.8, R.HL, [], 1, 0.02)
R.hn = run(@(k) uni_stim('noise', FS, 0.5, 0, 100, 8000, 0.05, 30300 + k), 0.5, R.HL, [], 48, 0.02)
R.fl_dur = [0.002 0.005 0.01 0.02 0.05 0.1 0.2 0.5 1 2]; R.fl_L = [40 65 85];
for i = 1:numel(R.fl_dur), d = R.fl_dur(i); R.fl{i} = run(@(k) uni_stim('tone', FS, d, 0, 1000, 0.001), d, R.fl_L, [], 1, 0.02); end
R.vm_L = 30:5:85; tone = @(k) uni_stim('tone', FS, 0.16, 0, 950, 0.01);
R.vm_q = run(tone, 0.16, R.vm_L, [], 1, 0.1); R.vm_hp = run(tone, 0.16, R.vm_L, {1900, 10000, -25}, 24, 0.1);
R.vm_lp = run(tone, 0.16, R.vm_L, {20, 800, -25}, 24, 0.1)
save('-v7', sprintf([ul_work() '/id/ps_%s.mat'], tag), 'R');
end
