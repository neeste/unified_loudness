% cache_part: part = 'step3','step4_<ib>','step5','sr','d400','d50'; writes /tmp/work/cache/<part>.mat with
% per-variant caches (cell over variants), same layouts as the v11/v13 caches.

here = ul_root(); V = uni_v2_setup(here); FS = V.FS; [Pv, lab] = ad_variants(V.P); if exist('vset', 'var'), Pv = vset(V.P); if exist('vlab','var'), lab = vlab; else, lab = {'dnstage'}; end; end; if ~exist('cdir', 'var'), cdir = [ul_work() '/cache']; end; nv = numel(Pv); ntok = 48;
G = struct('step3', -32:4:0, 'step4_1', -36:4:0, 'step4_2', -36:4:0, 'step4_3', -36:4:0, 'step5', -40:4:0, 'sr', -36:4:0, 'd400', -32:4:0, 'd50', -28:4:0); mdb = G.(part);
pick = @(C, v) cellfun(@(x) x{v}, C, 'UniformOutput', false);
O = struct('lab', {lab}, 'mdb', mdb);
switch part
case 'step3'
    D = V.D.viemeister; n = round(0.8 * FS); tt = (0:n-1) / FS; win = [0.15 0.65];
    car = @(tok) uni_stim('noise', FS, 0.8, 0.05, 1, 6000, 0, 4000 + tok);
    st = @(f) ad_stats(f, 77, ntok, V, Pv, win);
    R = st(@(tok) apply_ramp(car(tok), FS, 0.15)); C = cell(numel(D.fm), numel(mdb));
    io = 1:numel(D.fm); if exist('rev', 'var') && rev, io = fliplr(io); end
    for i = io
        C(i, :) = ckpt(part, i, @() arrayfun(@(j) st(@(tok) apply_ramp(pad_to(car_mod(car(tok), n, tt, D.fm(i), 10^(mdb(j)/20)), 8), FS, 0.15)), 1:numel(mdb), 'UniformOutput', false));
        fprintf('step3 fm %g\n', D.fm(i)); fflush(stdout); end
    O.Sref = R; O.St = C;
case {'step4_1', 'step4_2', 'step4_3'}
    ib = str2double(part(end)); D = V.D.dau97a_nb; bw = D.bw(ib); n = round(FS); tt = (0:n-1) / FS; win = [0.2 0.8];
    car = @(tok) uni_stim('noise', FS, 1.0, 0.05, 5000 - bw/2, 5000 + bw/2, 0, 8000 + 50*ib + tok);
    st = @(f) ad_stats(f, 65, ntok, V, Pv, win);
    R = st(@(tok) apply_ramp(car(tok), FS, 0.2)); C = cell(numel(D.fm), numel(mdb));
    io = 1:numel(D.fm); if exist('rev', 'var') && rev, io = fliplr(io); end
    for i = io
        C(i, :) = ckpt(part, i, @() arrayfun(@(j) st(@(tok) apply_ramp(nb_sam(car(tok), n, tt, D.fm(i), 10^(mdb(j)/20), bw, FS), FS, 0.2)), 1:numel(mdb), 'UniformOutput', false));
        fprintf('%s fm %g\n', part, D.fm(i)); fflush(stdout); end
    O.Sref = R; O.St = C;
case 'step5'
    D = V.D.dau97a_fig9; n = round(0.4 * FS); tt = (0:n-1) / FS; win = [0.02 0.38];
    tone = @(tok) [sqrt(2) * sin(2*pi*5000*tt), zeros(1, round(0.05*FS))];
    msk = @(tok) masker_complex(tt, 30, 3:7, 0.16, 6000 + tok);
    st = @(f) ad_stats(f, 65, ntok, V, Pv, win);
    O.Su = st(@(tok) apply_ramp(pad_to(tone(tok), 8), FS, 0.02));
    O.Sm = st(@(tok) apply_ramp(pad_to(env_apply(tone(tok), n, msk(tok)), 8), FS, 0.02));
    Cu = cell(numel(D.fm), numel(mdb)); Cm = Cu;
    io = 1:numel(D.fm); if exist('rev', 'var') && rev, io = fliplr(io); end
    for i = io, fm = D.fm(i);
        Cu(i, :) = ckpt([part 'u'], i, @() arrayfun(@(md) st(@(tok) apply_ramp(pad_to(env_apply(tone(tok), n, 1 + 10^(md/20) * sin(2*pi*fm*tt)), 8), FS, 0.02)), mdb, 'UniformOutput', false));
        Cm(i, :) = ckpt([part 'm'], i, @() arrayfun(@(md) st(@(tok) apply_ramp(pad_to(env_apply(tone(tok), n, msk(tok) + 10^(md/20) * sin(2*pi*fm*tt)), 8), FS, 0.02)), mdb, 'UniformOutput', false));
        fprintf('step5 fm %g\n', fm); fflush(stdout); end
    O.Stu = Cu; O.Stm = Cm;
case 'sr'
    fm = [8 16 32 64 128 256 512]; data = -23.86 + 10 * log10(1 + (fm / 140.5) .^ 2);
    win = [0.01 0.49]; n = round(0.5 * FS); tt = (0:n-1) / FS;
    st = @(f) ad_stats(f, 70, ntok, V, Pv, win);
    car = @(tok) uni_stim('noise', FS, 0.5, 0.05, 20, 15000, 0, 9000 + tok);
    ph = @(tok) 2*pi * mod(0.618034 * tok, 1);
    R = st(@(tok) apply_ramp(car(tok), FS, 0.01)); C = cell(numel(fm), numel(mdb));
    io = 1:numel(fm); if exist('rev', 'var') && rev, io = fliplr(io); end
    for i = io
        C(i, :) = ckpt(part, i, @() arrayfun(@(j) st(@(tok) apply_ramp(pad_to(sam_ph(car(tok), n, tt, fm(i), 10^(mdb(j)/20), ph(tok)), 8), FS, 0.01)), 1:numel(mdb), 'UniformOutput', false));
        fprintf('sr fm %g\n', fm(i)); fflush(stdout); end
    O.Sref = R; O.St = C; O.fm = fm; O.data = data; O.seg = 0.05;
case {'d400', 'd50'}
    D = V.D.dau97b_dur; rp = 0.0256;
    if strcmp(part, 'd400'), dm = 0.4; M = D.TD400; s = 1; else, dm = 0.05; M = D.TD50; s = 2; end
    fm = M(:, 1).'; data = M(:, 2).'; dur = dm + 2 * rp; n = round(dur * FS); tt = (0:n-1) / FS; win = [0 dur];
    seg = min(0.05, dur / 2); for v = 1:nv, Pv{v}.seg_s = seg; end
    st = @(f) ad_stats(f, 65, ntok, V, Pv, win);
    car = @(tok) uni_stim('noise', FS, dur, 0.05, 20, 6000, 0, 11000 + 100*s + tok);
    env = @(f, m) 1 + m * sin(2*pi*f*(tt - rp)) .* (tt >= rp & tt < rp + dm);
    R = st(@(tok) apply_ramp(pad_to(car(tok), 8), FS, rp)); C = cell(numel(fm), numel(mdb));
    io = 1:numel(fm); if exist('rev', 'var') && rev, io = fliplr(io); end
    for i = io
        C(i, :) = ckpt(part, i, @() arrayfun(@(j) st(@(tok) apply_ramp(pad_to(lc(car(tok), n, env(fm(i), 10^(mdb(j)/20))), 8), FS, rp)), 1:numel(mdb), 'UniformOutput', false));
        fprintf('%s fm %g\n', part, fm(i)); fflush(stdout); end
    O.Sref = R; O.St = C; O.fm = fm; O.data = data; O.seg = seg;
end
save('-v7', sprintf('%s/%s.mat', cdir, part), 'O');
fprintf('%s saved\n', part);
