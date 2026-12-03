%RUN_V2_STEP1_TIN  Tone-in-noise threshold versus signal duration (Jepsen et al. 2008 Fig. 4),
%   predicted with parameters fixed from v2 steps 2 and 3 (no refit).
%   2-kHz tone, 2.5-ms ramps, centred in Gaussian noise 0.02 to 5 kHz, 65 dB SPL,
%   500 ms, 10-ms ramps. Analysis window = whole masker.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
S3 = jsondecode(fileread(fullfile(here, 'results', 'v2_step3_tmtf.json')));
D = V.D.tin_dur; FS = V.FS; V.Lspl = 65; ntok = 16; win = [0.005 0.505];
n = round(0.5 * FS); tt = (0:n-1) / FS;
noise = @(tok) apply_ramp(uni_stim('noise', FS, 0.5, 0.05, 20, 5000, 0, 2000 + tok), FS, 0.01);
Lg = 30:2:80;   % tone level, dB SPL
res = struct();
for variant = {'pooled', 'profile'}
    v = variant{1}; s0 = S3.(v).sigma0; sm = S3.(v).sigma_m;
    Sref = uni_am_stats(noise, V.Lspl, ntok, V.pt, V.cfs, V.dz, V.P, win);
    th = zeros(size(D.dur_ms));
    for i = 1:numel(D.dur_ms)
        d = D.dur_ms(i) / 1000; nd = round(d * FS); t0 = round((n - nd) / 2);
        tone = zeros(1, numel(noise(1)));
        w = ones(1, nd); nr = round(0.0025 * FS); r = 0.5 * (1 - cos(pi * (0:nr-1) / nr));
        w(1:nr) = r; w(end-nr+1:end) = fliplr(r);
        tone(t0 + (1:nd)) = sqrt(2) * sin(2*pi*2000*(0:nd-1)/FS) .* w;
        mk = @(tok, L) noise(tok) + 10^((L - V.Lspl)/20) * tone;
        th(i) = uni_thr_grid(mk, [], Lg, V, win, ntok, s0, sm, v, Sref);
    end
    e = sqrt(mean((th - D.thr) .^ 2)); off = mean(th - D.thr); es = sqrt(mean((th - off - D.thr) .^ 2));
    fprintf('%-7s: model %s | data %s | RMS %.1f dB (%.1f dB after removing a %+.1f dB offset)\n', v, ...
        sprintf('%6.1f', th), sprintf('%6.1f', D.thr), e, es, off);
    res.(v) = struct('dur_ms', D.dur_ms, 'thr', th, 'data', D.thr, 'rms', e, 'rms_shape', es, 'offset', off);
end
fid = fopen(fullfile(here, 'results', 'v2_step1_tin.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
