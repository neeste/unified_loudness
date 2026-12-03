function id_thr()
%ID_THR  Window-mean loudness-channel rate A_k (60 CFs) for tones in quiet near threshold:
%   frequency series (500-ms tones, 10-ms ramps) and duration series at 1 kHz (2-ms ramps).
here = ul_root(); V = uni_v2_setup(here);
FS = 32000; FB = []; a0 = exp(-1 / (V.P.tau0 * 4000));
R.f = [125 250 500 1000 2000 3000 4000 6000 8000]; R.Lf = -20:1:60; R.dur = [0.005 0.01 0.02 0.05 0.1 0.2 0.5 1]; R.Ld = -20:1:60;
    function A = prof(x, Lg, dur)
        x = [zeros(1, 0.02*FS), x, zeros(1, 0.1*FS)]; x = [x, zeros(1, mod(-numel(x), 8))];
        [e, FB] = uni_fb(x, FB); tt = (0:size(e, 2)-1) / 4000; win = tt >= 0.02 & tt < 0.02 + dur + 0.005;
        A = zeros(60, numel(Lg));
        for il = 1:numel(Lg), s = uni_rate(e, Lg(il), V.pt, V.P); L0 = filter(1 - a0, [1, -a0], s, [], 2); A(:, il) = mean(L0(:, win), 2); end
    end
for i = 1:numel(R.f), R.Af{i} = prof(uni_stim('tone', FS, 0.5, 0, R.f(i), 0.01), R.Lf, 0.5); end
for i = 1:numel(R.dur), R.Ad{i} = prof(uni_stim('tone', FS, R.dur(i), 0, 1000, 0.002), R.Ld, R.dur(i)); end
R.A0 = prof(zeros(1, 0.5*FS), 0, 0.5);    % silence
R.cfs = V.cfs; save('-v7', [ul_work() '/id/id_thr.mat'], 'R');
end
