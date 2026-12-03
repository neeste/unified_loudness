function id_profiles4()
%ID_PROFILES4  Per-CF window-mean loudness channel A_k at L and L + h (tone level only) for
%   Florentine (1986): 1-kHz tone, 1-ms ramps, 2 ms to 2 s, 40/65/85 dB SPL, quiet;
%   Viemeister (1972): 950-Hz tone, 160 ms, 10-ms ramps, 30-85 dB SPL, quiet, and continuous noise
%   high-pass 1900-10000 Hz or low-pass 20-800 Hz at spectrum level I - 25 dB (noise level tracks I).
here = ul_root(); V = uni_v2_setup(here);
z = ul_hz2erbrate(V.cfs); Q.zdist = abs(bsxfun(@minus, z(:), z(:).')); Q.p = 2.117; Q.sig = 3.51; Q.s0 = 3.91;
FS = 32000; h = 0.5; FB = []; a0 = exp(-1 / (V.P.tau0 * 4000));
    function A = prof(x, L)
        [e, FB] = uni_fb(x, FB); s = uni_rate(e, L, V.pt, V.P); L0 = filter(1 - a0, [1, -a0], s, [], 2); A = L0;
    end
    function out = run(fc, dur, ramp, Lg, mk, ntok, t0)
        % mk: [] (quiet) or {f_lo, f_hi, spectrum level re tone (dB)}; tone starts at t0 inside the masker
        out = zeros(60, numel(Lg), 2, ntok);
        tone = uni_stim('tone', FS, dur, 0, fc, ramp);
        for tk = 1:ntok
            if isempty(mk)
                x0 = [zeros(1, round(t0*FS)), tone, zeros(1, round(0.1*FS))]; m = 0 * x0;
            else
                n = uni_stim('noise', FS, dur + t0 + 0.1, 0, mk{1}, mk{2}, 0.01, 50500 + tk);
                m = n * 10 ^ ((mk{3} + 10*log10(mk{2} - mk{1})) / 20);
                x0 = 0 * m; x0(round(t0*FS) + (1:numel(tone))) = tone;
            end
            x0 = [x0, zeros(1, mod(-numel(x0), 8))]; m = [m, zeros(1, numel(x0) - numel(m))];
            tt = (0:numel(x0)/8 - 1) / 4000; win = tt >= t0 & tt < t0 + dur + 0.005;
            for il = 1:numel(Lg), for ih = 1:2
                L0 = prof(10 ^ ((ih - 1) * h / 20) * x0 + m, Lg(il));   % tone at Lg(+h), masker re Lg
                out(:, il, ih, tk) = mean(L0(:, win), 2);
            end, end
        end
    end
R.h = h;
R.fl_dur = [0.002 0.005 0.01 0.02 0.05 0.1 0.2 0.5 1 2]; R.fl_L = [40 65 85];
for i = 1:numel(R.fl_dur), tic; R.fl{i} = run(1000, R.fl_dur(i), 0.001, R.fl_L, [], 1, 0.02); toc, end
R.vm_L = 30:5:85;
tic; R.vm_q = run(950, 0.16, 0.01, R.vm_L, [], 1, 0.1); toc
tic; R.vm_hp = run(950, 0.16, 0.01, R.vm_L, {1900, 10000, -25}, 24, 0.1); toc
tic; R.vm_lp = run(950, 0.16, 0.01, R.vm_L, {20, 800, -25}, 24, 0.1); toc
dz = V.dz; save('-v7', [ul_work() '/id/id_profiles4.mat'], 'R', 'Q', 'dz');
end
