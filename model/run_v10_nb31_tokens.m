%RUN_V10_NB31_TOKENS  31-Hz-band TMTF (Dau 1997a) with 48 tokens per condition, to test whether the
%   covariance decision is biased by the small token sample (12) used in the fits.
%   Thresholds with the Version 5 linear-MFB parameters for 12, 24 and 48 tokens.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
FS = V.FS; P = V.P; P.mod_hp_ratio = 0.5; P.seg_s = 0.05;
D = V.D.dau97a_nb; ib = 2; bw = D.bw(ib); ntok = 48; mdb = -44:2:0;
n = round(1.0 * FS); tt = (0:n-1) / FS; win = [0.2 0.8];
car = @(tok) uni_stim('noise', FS, 1.0, 0.05, 5000 - bw/2, 5000 + bw/2, 0, 20000 + tok);
st = @(mk) uni_am_stats_seg(mk, 65, ntok, V.pt, V.cfs, V.dz, P, win);
Sref = st(@(tok) apply_ramp(car(tok), FS, 0.2));
St = cell(numel(D.fm), numel(mdb));
for i = 1:numel(D.fm)
    for j = 1:numel(mdb)
        m = 10^(mdb(j)/20);
        St{i, j} = st(@(tok) apply_ramp(nb_sam(car(tok), n, tt, D.fm(i), m, bw, FS), FS, 0.2));
    end
    fprintf('fm %d\n', D.fm(i)); fflush(stdout);
end
save('-v7', fullfile(here, 'results', 'v10_cache_nb31.mat'), 'Sref', 'St', 'mdb');
S2 = jsondecode(fileread(fullfile(here, 'results', 'v2_step2_jnd.json'))); s0 = S2(strcmp({S2.rule}, 'profile log')).k;
sub = @(S, k) struct('dc', S.dc(1:k, :), 'Aseg', S.Aseg(1:k, :, :, :));
for k = [12 24 48]
    for r = 1:2
        if r == 1, F = @(S) uni_feat_cyc(sub(S, k), 0.01, 2, V.P.mod_cfs, 0.05); sm = 0.306; ndc = 60; lab = 'profile';
        else, F = @(S) uni_feat_pooled(sub(S, k), 0.03, 2, V.P.mod_cfs, 0.05, V.dz, V.P.w0, V.P.wm); sm = 0.062; ndc = 1; lab = 'pooled'; end
        Xr = F(Sref); X = cellfun(F, St, 'UniformOutput', false);
        th = arrayfun(@(i) threshold_m(cellfun(@(x) uni_dprime_cov(x, Xr, s0, sm, 'cov', ndc), X(i, :)), mdb), 1:numel(D.fm));
        fprintf('ntok %2d %-8s model %s | data %s | RMS %.1f dB\n', k, lab, sprintf('%6.1f', th), sprintf('%6.1f', D.thr(ib, :)), sqrt(mean((th - D.thr(ib, :)) .^ 2)));
        fflush(stdout);
    end
end
