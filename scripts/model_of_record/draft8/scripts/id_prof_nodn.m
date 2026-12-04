function id_prof_nodn(part, RR, sfx)
%ID_PROF_NODN  Fiber-group window means WITHOUT the fiber-group DN (Eq. 6), for ID stimuli and tones in quiet.
%   Stores P = window mean of max(L0,0) (so x2 = w (P + r) and the window-mean x1 follow) and the per-sample
%   window mean of x1 = Ar/(1+Ar/Asat), Ar = max(L0,0) + r, on a grid of Asat and r.
%   part: 'h' Houtsma, 'f' Florentine, 'v' Viemeister, 'k' 1-kHz tone in quiet and HP noise, 't' thresholds in quiet.
here = ul_root(); V = uni_v2_setup(here);
AS = [0.25 0.5 1.0083 2 4]; if nargin < 2, RR = [0.1 0.15 0.2 0.25 0.3]; end; if nargin < 3, sfx = ''; end
FS = 32000; h = 0.5; FB = []; a0 = exp(-1 / (V.P.tau0 * 4000));
    function [P, X] = rd(L0)
        Lp = max(L0, 0); P = mean(Lp, 2); X = zeros(60, numel(AS), numel(RR));
        for ir = 1:numel(RR), Ar = Lp + RR(ir);
            for ia = 1:numel(AS), X(:, ia, ir) = mean(Ar ./ (1 + Ar / AS(ia)), 2); end
        end
    end
    function O = run(gen, dur, Lg, mk, ntok, t0)
        O.P = zeros(60, numel(Lg), 2, ntok); O.X = zeros(60, numel(Lg), 2, ntok, numel(AS), numel(RR));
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
                s = uni_rate(e, Lg(il), V.pt, V.P); L0 = filter(1 - a0, [1, -a0], s, [], 2);
                [O.P(:, il, ih, tk), O.X(:, il, ih, tk, :, :)] = rd(L0(:, win));
            end, end
        end
    end
    function O = tq(x, Lg, dur)
        x = [zeros(1, 0.02*FS), x, zeros(1, 0.1*FS)]; x = [x, zeros(1, mod(-numel(x), 8))];
        [e, FB] = uni_fb(x, FB); tt = (0:size(e, 2)-1) / 4000; win = tt >= 0.02 & tt < 0.02 + dur + 0.005;
        O.P = zeros(60, numel(Lg)); O.X = zeros(60, numel(Lg), numel(AS), numel(RR));
        for il = 1:numel(Lg)
            s = uni_rate(e, Lg(il), V.pt, V.P); L0 = filter(1 - a0, [1, -a0], s, [], 2);
            [O.P(:, il), O.X(:, il, :, :)] = rd(L0(:, win));
        end
    end
R.h = h; R.AS = AS; R.RR = RR;
switch part
case 'h'
    R.HL = 20:10:70;
    R.ht = run(@(k) uni_stim('tone', FS, 0.8, 0, 1000, 0.125), 0.8, R.HL, [], 1, 0.02);
    R.hn = run(@(k) uni_stim('noise', FS, 0.5, 0, 100, 8000, 0.05, 30300 + k), 0.5, R.HL, [], 48, 0.02);
case 'f'
    R.fl_dur = [0.002 0.005 0.01 0.02 0.05 0.1 0.2 0.5 1 2]; R.fl_L = [40 65 85];
    for i = 1:numel(R.fl_dur), d = R.fl_dur(i); R.fl{i} = run(@(k) uni_stim('tone', FS, d, 0, 1000, 0.001), d, R.fl_L, [], 1, 0.02); end
case 'v'
    R.vm_L = 30:5:85; tone = @(k) uni_stim('tone', FS, 0.16, 0, 950, 0.01);
    R.vm_q = run(tone, 0.16, R.vm_L, [], 1, 0.1); R.vm_hp = run(tone, 0.16, R.vm_L, {1900, 10000, -25}, 24, 0.1);
    R.vm_lp = run(tone, 0.16, R.vm_L, {20, 800, -25}, 24, 0.1);
case 'k'
    R.vm_L = 60:5:85; tone = @(k) uni_stim('tone', FS, 0.16, 0, 1000, 0.01);
    R.vm_q = run(tone, 0.16, R.vm_L, [], 1, 0.1); R.vm_hp = run(tone, 0.16, R.vm_L, {1900, 10000, -25}, 24, 0.1);
case 't'
    R.f = [125 250 500 1000 2000 3000 4000 6000 8000]; R.Lf = -20:0.5:60; R.dur = [0.005 0.01 0.02 0.05 0.1 0.2 0.5 1];
    for i = 1:numel(R.f), R.tf{i} = tq(uni_stim('tone', FS, 0.5, 0, R.f(i), 0.01), R.Lf, 0.5); end
    for i = 1:numel(R.dur), R.td{i} = tq(uni_stim('tone', FS, R.dur(i), 0, 1000, 0.002), R.Lf, R.dur(i)); end
    R.t0 = tq(zeros(1, 0.5*FS), 0, 0.5);
end
save('-v7', sprintf([ul_work() '/id/nodn_%s%s.mat'], part, sfx), 'R');
end
