%RUN_V2_STEP45  Narrowband TMTFs (Dau 1997a) and AM masking by a harmonic complex
%   (Dau 1997a Fig. 9), predicted with all parameters fixed from v2 steps 2 and 3.
%   Step 4: 5-kHz Gaussian-noise carriers, bandwidths 3, 31, 314 Hz, 65 dB SPL,
%   1 s with 200-ms ramps, equal power in each interval (level compensated);
%   the 314-Hz band is filtered after modulation, the others are not.
%   Step 5: 5-kHz tone, 65 dB SPL, 400 ms, 20-ms ramps; masker = components
%   3 to 7 of a 30-Hz harmonic modulation complex, each m = 0.16, random phases;
%   signal SAM 20 to 120 Hz. Masking = masked minus unmasked threshold.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); V = uni_v2_setup(here);
S2 = jsondecode(fileread(fullfile(here, 'results', 'v2_step2_jnd.json')));
S3 = jsondecode(fileread(fullfile(here, 'results', 'v2_step3_tmtf.json')));
if ~exist('part', 'var'), part = 'both'; end
FS = V.FS; ntok = 12; V.Lspl = 65; mdb = -36:2:0;
if strcmp(part, 'step5'), mdb = -60:2:0; end
variants = {'pooled', 'profile'};
res = struct();
if any(strcmp(part, {'both', 'step4'}))
    D = V.D.dau97a_nb;
    n = round(1.0 * FS); tt = (0:n-1) / FS; win = [0.2 0.8];
    for ib = 1:3
        bw = D.bw(ib);
        car = @(tok) uni_stim('noise', FS, 1.0, 0.05, 5000 - bw/2, 5000 + bw/2, 0, 8000 + 50*ib + tok);
        ref = @(tok) apply_ramp(car(tok), FS, 0.2);
        St = cell(numel(D.fm), numel(mdb));
        Sref = uni_am_stats(ref, V.Lspl, ntok, V.pt, V.cfs, V.dz, V.P, win);
        for i = 1:numel(D.fm)
            for j = 1:numel(mdb)
                m = 10^(mdb(j)/20);
                mk = @(tok) apply_ramp(nb_sam(car(tok), n, tt, D.fm(i), m, bw, FS), FS, 0.2);
                St{i, j} = uni_am_stats(mk, V.Lspl, ntok, V.pt, V.cfs, V.dz, V.P, win);
            end
        end
        for iv = 1:2
            v = variants{iv}; s0 = S3.(v).sigma0; sm = S3.(v).sigma_m;
            th = arrayfun(@(i) threshold_m(cellfun(@(S) uni_dprime_stats(S, Sref, s0, sm, 'detect', v), St(i, :)), mdb), 1:numel(D.fm));
            e = sqrt(mean((th - D.thr(ib, :)) .^ 2));
            res.step4.(v).(sprintf('bw%d', bw)) = struct('thr', th, 'data', D.thr(ib, :), 'rms', e);
            fprintf('step 4 bw %3d %-7s: model %s | data %s | RMS %.1f dB\n', bw, v, sprintf('%6.1f', th), sprintf('%6.1f', D.thr(ib, :)), e);
        end
    end
end
if any(strcmp(part, {'both', 'step5'}))
    D = V.D.dau97a_fig9;
    n = round(0.4 * FS); tt = (0:n-1) / FS; win = [0.02 0.38];
    tone = @(tok) [sqrt(2) * sin(2*pi*5000*tt), zeros(1, round(0.05*FS))];
    msk = @(tok) masker_complex(tt, 30, 3:7, 0.16, 6000 + tok);
    mk_ref_u = @(tok) apply_ramp(pad_to(tone(tok), 8), FS, 0.02);
    mk_ref_m = @(tok) apply_ramp(pad_to(env_apply(tone(tok), n, msk(tok)), 8), FS, 0.02);
    for iv = 1:2
        v = variants{iv}; s0 = S3.(v).sigma0; sm = S3.(v).sigma_m;
        thu = zeros(size(D.fm)); thm = thu;
        Su = uni_am_stats(mk_ref_u, V.Lspl, ntok, V.pt, V.cfs, V.dz, V.P, win);
        Sm = uni_am_stats(mk_ref_m, V.Lspl, ntok, V.pt, V.cfs, V.dz, V.P, win);
        for i = 1:numel(D.fm)
            fm = D.fm(i);
            su = @(tok, md) apply_ramp(pad_to(env_apply(tone(tok), n, 1 + 10^(md/20) * sin(2*pi*fm*tt)), 8), FS, 0.02);
            sm_ = @(tok, md) apply_ramp(pad_to(env_apply(tone(tok), n, msk(tok) + 10^(md/20) * sin(2*pi*fm*tt)), 8), FS, 0.02);
            thu(i) = uni_thr_grid(su, [], mdb, V, win, ntok, s0, sm, v, Su);
            thm(i) = uni_thr_grid(sm_, [], mdb, V, win, ntok, s0, sm, v, Sm);
        end
        mask = thm - thu; e = sqrt(mean((mask - D.mean) .^ 2));
        res.step5.(v) = struct('fm', D.fm, 'unmasked', thu, 'masked', thm, 'masking', mask, 'data', D.mean, 'rms', e);
        fprintf('step 5 %-7s: masking %s | data %s | RMS %.1f dB\n', v, sprintf('%5.1f', mask), sprintf('%5.1f', D.mean), e);
        fprintf('               unmasked thresholds %s\n', sprintf('%6.1f', thu));
    end
end
fid = fopen(fullfile(here, 'results', sprintf('v2_step45_%s.json', part)), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
