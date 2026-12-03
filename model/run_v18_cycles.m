%RUN_V18_CYCLES  Cycle-count test and skirt diagnosis (Version 11). Default front end (v13 variant 1,
%   channels 4-256 Hz, 300-Hz envelope lowpass) and the order-4 4-Hz skirt (v17 variant 3).
%   cond: 'v_4_cont', 'v_4_1cyc', 'v_2.5_cont', 'vlong_4_cont' (Viemeister paradigm: 1-6000 Hz noise,
%   77 dB, 150-ms ramps, no level compensation; 0.8-s carrier with window 0.15-0.65 s, or 1.6-s carrier
%   with window 0.15-1.45 s), or 'd_<fm>_<dur ms>' (Dau 1997b paradigm: 20-6000 Hz, 65 dB, modulation
%   gated in the steady part, 25.6-ms ramps, level compensated, window = whole stimulus).
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, 'unified')); addpath(fullfile(here, 'src'));
V = uni_v2_setup(here); FS = V.FS; P0 = V.P; P0.seg_s = 0.05; ntok = 48; mdb = -44:4:0;
[Pa, la] = v13_variants(P0); [Pb, lb] = v17_variants(P0); Pv = {Pa{1}, Pb{3}};
if strncmp(cond, 'v', 1)
    T = 0.8; win = [0.15 0.65]; if strncmp(cond, 'vlong', 5), T = 1.6; win = [0.15 1.45]; end
    q = strsplit(cond, '_'); fm = str2double(q{2}); n = round(T * FS); tt = (0:n-1) / FS;
    if numel(q) >= 4 && q{4}(1) == 'w', win(2) = str2double(q{4}(2:end)) / 1000; end   % e.g. _w600: window end 0.6 s
    if strcmp(q{3}, '1cyc'), t0 = T/2 - 0.5/fm; g = tt >= t0 & tt < t0 + 1/fm; else, t0 = 0; g = true(size(tt)); end
    car = @(tok) uni_stim('noise', FS, T, 0.05, 1, 6000, 0, 30000 + 4000 + tok);
    mk = @(tok, m) apply_ramp(pad_to(car(tok)(1:n) .* (1 + m * sin(2*pi*fm*(tt - t0)) .* g), 8), FS, 0.15);
    st = @(f) uni_am_stats_multi(f, 77, ntok, V.pt, V.cfs, V.dz, Pv, win);
    R = st(@(tok) apply_ramp(pad_to(car(tok)(1:n), 8), FS, 0.15));
    for v = 1:2, Pv{v}.seg_s = 0.05; end
else
    q = strsplit(cond, '_'); fm = str2double(q{2}); dm = str2double(q{3}) / 1000; rp = 0.0256;
    dur = dm + 2 * rp; n = round(dur * FS); tt = (0:n-1) / FS; win = [0 dur];
    seg = min(0.05, dur / 2); for v = 1:2, Pv{v}.seg_s = seg; end
    car = @(tok) uni_stim('noise', FS, dur, 0.05, 20, 6000, 0, 11000 + 100 + tok);
    env = @(m) 1 + m * sin(2*pi*fm*(tt - rp)) .* (tt >= rp & tt < rp + dm);
    mk = @(tok, m) apply_ramp(pad_to(lc(car(tok), n, env(m)), 8), FS, rp);
    st = @(f) uni_am_stats_multi(f, 65, ntok, V.pt, V.cfs, V.dz, Pv, win);
    R = st(@(tok) apply_ramp(pad_to(car(tok), 8), FS, rp));
end
C = cell(1, numel(mdb));
for j = 1:numel(mdb), C{j} = st(@(tok) mk(tok, 10^(mdb(j)/20))); end
seg = Pv{1}.seg_s;
for v = 1:2
    Sref = R{v}; St = cellfun(@(x) x{v}, C, 'UniformOutput', false);
    save('-v7', fullfile(here, 'results', sprintf('v18_%d_%s.mat', v, cond)), 'Sref', 'St', 'mdb', 'seg', 'fm');
end
fprintf('%s done\n', cond);
