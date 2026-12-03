%RUN_V12_HELDOUT (48 tokens, 48-token refit parameters)_SR  Held-out prediction (no refit): broadband-noise TMTF of Shen and Richards (2013),
%   traditional-procedure mean of five listeners, Phi = -S + 10 log10(1 + (fm/fc)^2) with
%   S = 23.86 dB, fc = 140.5 Hz (Table II). Noise 20 Hz to 15 kHz (bandwidth not stated; assumption),
%   70 dB SPL, 500 ms with 10-ms raised-cosine ramps, SAM with random starting phase, level compensated.
%   Linear MFB (v6 front end) with the parameters fitted in Version 5, profile and pooled DVs.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
FS = V.FS; P = V.P; P.mod_hp_ratio = 0.5; P.mod_cfs = [4 8 16 32 64 128]; P.env_lp = 150; P.seg_s = 0.05;
fm = [8 16 32 64 128 256 512]; data = -23.86 + 10 * log10(1 + (fm / 140.5) .^ 2);
ntok = 48; win = [0.01 0.49]; mdb = -40:4:0; n = round(0.5 * FS); tt = (0:n-1) / FS;
st = @(mk) uni_am_stats_seg(mk, 70, ntok, V.pt, V.cfs, V.dz, P, win);
car = @(tok) uni_stim('noise', FS, 0.5, 0.05, 20, 15000, 0, 9000 + tok);
ph = @(tok) 2*pi * mod(0.618034 * tok, 1);
sam = @(tok, f, m) apply_ramp(pad_to(sam_ph(car(tok), n, tt, f, m, ph(tok)), 8), FS, 0.01);
Sref = st(@(tok) apply_ramp(car(tok), FS, 0.01));
St = cell(numel(fm), numel(mdb));
for i = 1:numel(fm)
    for j = 1:numel(mdb), St{i, j} = st(@(tok) sam(tok, fm(i), 10^(mdb(j)/20))); end
    fprintf('SR fm %d\n', fm(i)); fflush(stdout);
end
save('-v7', fullfile(here, 'results', 'v12_cache_sr.mat'), 'Sref', 'St', 'mdb', 'fm', 'data');
S2 = jsondecode(fileread(fullfile(here, 'results', 'v2_step2_jnd.json'))); s0 = S2(strcmp({S2.rule}, 'profile log')).k;
fms = [4 8 16 32 64 128]; out = struct();   % Version 7 channels
cfg = {'profile', 4, 0.01, 0.401, 60; 'pooled', 4, 0.1, 0.017, 1};
for r = 1:2
    if r == 1, F = @(S) uni_feat_cyc(S, cfg{r,3}, cfg{r,2}, fms, 0.05);
    else, F = @(S) uni_feat_pooled(S, cfg{r,3}, cfg{r,2}, fms, 0.05, V.dz, V.P.w0, V.P.wm); end
    Xr = F(Sref); X = cellfun(F, St, 'UniformOutput', false);
    th = arrayfun(@(i) threshold_m(cellfun(@(x) uni_dprime_cov(x, Xr, s0, cfg{r,4}, 'cov', cfg{r,5}), X(i, :)), mdb), 1:numel(fm));
    e = sqrt(mean((th - data) .^ 2));
    fprintf('%-8s model %s\n         data  %s | RMS %.1f dB\n', cfg{r,1}, sprintf('%6.1f', th), sprintf('%6.1f', data), e);
    out.(cfg{r,1}) = struct('thr', th, 'rms', e);
end
out.fm = fm; out.data = data;
fid = fopen(fullfile(here, 'results', 'v12_heldout_sr.json'), 'w'); fprintf(fid, '%s', jsonencode(out)); fclose(fid);
