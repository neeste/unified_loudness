function id_profiles()
%ID_PROFILES  per-CF window-mean L0 at L (base level only) for the intensity-discrimination conditions. Output id_cache.mat.
here = ul_root(); V = uni_v2_setup(here);
z = ul_hz2erbrate(V.cfs); Q.zdist = abs(bsxfun(@minus, z(:), z(:).'));
Q.p = 2.117; Q.sig = 3.51; Q.s0 = 3.91;            % divnorm/dn_inst.json (M2c, inst, refit)
h = 0.5; Lg = 0:5:100; ntok = 48; FS = 32000; FB = [];
fprintf('w0 %.3f tau0 %.3f\n', V.P.w0, V.P.tau0);
    function out = run(x_fn, ntok_, dur, pad, Lgrid, extra)
        out = zeros(60, numel(Lgrid), ntok_);
        for tk = 1:ntok_
            [x, xm] = x_fn(tk);
            [e1, FB] = uni_fb(x, FB);
            if ~isempty(xm), [em, FB] = uni_fb(xm, FB); end
            tt = (0:size(e1, 2)-1) / 4000; win = tt < dur + 0.01;
            for il = 1:numel(Lgrid)
                for ih = 1:1
                    Lt = Lgrid(il) + (ih - 1) * h;
                    if isempty(xm)
                        out(:, il, tk) = prof(e1, Lt, V, win);
                    else   % tone at Lt plus masker at Lgrid + extra (fixed across intervals); add waveforms
                        g = 10 ^ ((Lt - (Lgrid(il) + extra)) / 20);
                        [ee, FB] = uni_fb(g * x + xm, FB);
                        out(:, il, tk) = prof(ee, Lgrid(il) + extra, V, win);
                    end
                    
                end
            end
        end
    end
R = struct('L', Lg, 'h', h);
% Houtsma et al. (1980): 1-kHz tone 800 ms (125-ms ramps); noise 100-8000 Hz 500 ms (50-ms ramps)
tic; R.tone = run(@(k) deal(uni_stim('tone', FS, 0.8, 0.1, 1000, 0.125), []), 1, 0.8, 0.1, Lg, 0); toc
tic; R.noise = run(@(k) deal(uni_stim('noise', FS, 0.5, 0.1, 100, 8000, 0.05, 30300 + k), []), ntok, 0.5, 0.1, Lg, 0); toc
% duration: 1-kHz tone, 5-ms ramps, steady durations below (total = dur)
R.dur = [0.01 0.02 0.05 0.1 0.2 0.5 1]; R.Ldur = [30 50 70 90];
for id = 1:numel(R.dur)
    d = R.dur(id); tic;
    R.tone_dur{id} = run(@(k) deal(uni_stim('tone', FS, d, 0.1, 1000, 0.005), []), 1, d, 0.1, R.Ldur, 0); toc
end
% 1-kHz tone 500 ms (10-ms ramps) in running high-pass noise 1.5-8 kHz, noise overall level = tone - 10 dB
mk = @(k) deal(uni_stim('tone', FS, 0.5, 0.1, 1000, 0.01), uni_stim('noise', FS, 0.5, 0.1, 1500, 8000, 0.01, 40400 + k));
tic; R.tone_hp = run(mk, 24, 0.5, 0.1, Lg, -10); toc
tic; R.tone_q = run(@(k) deal(uni_stim('tone', FS, 0.5, 0.1, 1000, 0.01), []), 1, 0.5, 0.1, Lg, 0); toc
dz = V.dz; save('-v7', [ul_work() '/id/id_profiles.mat'], 'R', 'Q', 'dz');
end
function a = prof(env, L, V, win)
s = uni_rate(env, L, V.pt, V.P); a0 = exp(-1 / (V.P.tau0 * 4000));
L0 = filter(1 - a0, [1, -a0], s, [], 2); a = mean(L0(:, win), 2);
end
