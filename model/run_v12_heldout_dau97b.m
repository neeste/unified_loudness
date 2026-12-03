%RUN_V12_HELDOUT (48 tokens, 48-token refit parameters)_DAU97B  Held-out prediction (no refit): Dau et al. (1997b) Fig. 9, subject TD,
%   SAM detection versus modulation rate for modulation durations of 400 and 50 ms.
%   Gaussian noise 20 Hz to 6 kHz, 65 dB SPL, gated; 25.6-ms raised-cosine ramps; modulation
%   only in the steady part (carrier = modulation duration + 51.2 ms); zero onset phase; level
%   compensated; independent noise per interval. Linear MFB (v6) with Version 5 parameters.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
FS = V.FS; P = V.P; P.mod_hp_ratio = 0.5; P.mod_cfs = [4 8 16 32 64 128]; P.env_lp = 150; P.seg_s = 0.05;
D = V.D.dau97b_dur; S2 = jsondecode(fileread(fullfile(here, 'results', 'v2_step2_jnd.json')));
s0 = S2(strcmp({S2.rule}, 'profile log')).k; fms = [4 8 16 32 64 128]; rp = 0.0256;   % Version 7 channels
sets = {0.4, D.TD400; 0.05, D.TD50}; ntok = 48; mdb = -40:4:0; out = struct();
cfg = {'profile', 4, 0.01, 0.401, 60; 'pooled', 4, 0.1, 0.017, 1};
for s = 1:2
    dm = sets{s, 1}; fm = sets{s, 2}(:, 1).'; data = sets{s, 2}(:, 2).';
    dur = dm + 2 * rp; n = round(dur * FS); tt = (0:n-1) / FS;
    win = [0 dur]; Pq = P; Pq.seg_s = min(0.05, dur / 2);
    st = @(mk) uni_am_stats_seg(mk, 65, ntok, V.pt, V.cfs, V.dz, Pq, win);
    car = @(tok) uni_stim('noise', FS, dur, 0.05, 20, 6000, 0, 11000 + 100*s + tok);
    env = @(f, m) 1 + m * sin(2*pi*f*(tt - rp)) .* (tt >= rp & tt < rp + dm);
    mk = @(tok, f, m) apply_ramp(pad_to(lc(car(tok), n, env(f, m)), 8), FS, rp);
    Sref = st(@(tok) apply_ramp(pad_to(car(tok), 8), FS, rp));
    St = cell(numel(fm), numel(mdb));
    for i = 1:numel(fm)
        for j = 1:numel(mdb), St{i, j} = st(@(tok) mk(tok, fm(i), 10^(mdb(j)/20))); end
    end
    for r = 1:2
        if r == 1, F = @(S) uni_feat_cyc(S, cfg{r,3}, cfg{r,2}, fms, Pq.seg_s);
        else, F = @(S) uni_feat_pooled(S, cfg{r,3}, cfg{r,2}, fms, Pq.seg_s, V.dz, V.P.w0, V.P.wm); end
        Xr = F(Sref); X = cellfun(F, St, 'UniformOutput', false);
        th = arrayfun(@(i) threshold_m(cellfun(@(x) uni_dprime_cov(x, Xr, s0, cfg{r,4}, 'cov', cfg{r,5}), X(i, :)), mdb), 1:numel(fm));
        e = sqrt(mean((th - data) .^ 2));
        fprintf('%3.0f ms %-8s fm %s\n               model %s\n               data  %s | RMS %.1f dB\n', 1000*dm, cfg{r,1}, sprintf('%6.1f', fm), sprintf('%6.1f', th), sprintf('%6.1f', data), e);
        fflush(stdout);
        out.(sprintf('d%d_%s', round(1000*dm), cfg{r,1})) = struct('fm', fm, 'thr', th, 'data', data, 'rms', e);
    end
end
fid = fopen(fullfile(here, 'results', 'v12_heldout_dau97b.json'), 'w'); fprintf(fid, '%s', jsonencode(out)); fclose(fid);
