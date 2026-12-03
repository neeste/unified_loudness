function thr_ps()
%THR_PS  Per-sample fiber-group DN window means for tones in quiet (id_thr stimuli), default groups.
here = ul_root(); V = uni_v2_setup(here);
z = ul_hz2erbrate(V.cfs); W = exp(-0.5 * (abs(z(:) - z(:).') / 3.51) .^ 2); dz = V.dz;
G = struct('r', 0.1, 'Asat', 1.0083, 'w', 0.0050, 'p', 2.117, 's0', 3.91);
FS = 32000; FB = []; a0 = exp(-1 / (V.P.tau0 * 4000));
    function y = dnx(x)
        x = max(x, 1e-12); E = max(dz * (W * x), 1e-12); y = x .* ((x + G.s0) ./ (E + G.s0)) .^ (G.p - 1);
    end
    function [Y1, Y2] = prof(x, Lg, dur)
        x = [zeros(1, 0.02*FS), x, zeros(1, 0.1*FS)]; x = [x, zeros(1, mod(-numel(x), 8))];
        [e, FB] = uni_fb(x, FB); tt = (0:size(e, 2)-1) / 4000; win = tt >= 0.02 & tt < 0.02 + dur + 0.005;
        Y1 = zeros(60, numel(Lg)); Y2 = Y1;
        for il = 1:numel(Lg)
            s = uni_rate(e, Lg(il), V.pt, V.P); L0 = filter(1 - a0, [1, -a0], s, [], 2); Ar = max(L0(:, win), 0) + G.r;
            Y1(:, il) = mean(dnx(Ar ./ (1 + Ar / G.Asat)), 2); Y2(:, il) = mean(dnx(G.w * Ar), 2);
        end
    end
R.f = [125 250 500 1000 2000 3000 4000 6000 8000]; R.Lf = -20:1:60; R.dur = [0.005 0.01 0.02 0.05 0.1 0.2 0.5 1]; R.Ld = -20:1:60;
for i = 1:numel(R.f), [R.Yf1{i}, R.Yf2{i}] = prof(uni_stim('tone', FS, 0.5, 0, R.f(i), 0.01), R.Lf, 0.5); end
for i = 1:numel(R.dur), [R.Yd1{i}, R.Yd2{i}] = prof(uni_stim('tone', FS, R.dur(i), 0, 1000, 0.002), R.Ld, R.dur(i)); end
[R.Y01, R.Y02] = prof(zeros(1, 0.5*FS), 0, 0.5);
save('-v7', [ul_work() '/id/thr_ps.mat'], 'R');
end
