% fit_eval_dng2: AM fit on fiber-group DN caches (cache_dng: 1 = y1 + y2, 2 = high-SR y1, 3 = low-SR y2).
% vv = variant indices whose features are concatenated (DC features first). Poisson DC noise var(ln y) = 1/(c T_eff y).
here = ul_root(); V = uni_v2_setup(here);
S2 = jsondecode(fileread(fullfile(here, 'results', 'v2_step2_jnd.json'))); s0 = S2(strcmp({S2.rule}, 'profile log')).k;
if ~exist('cdirf', 'var'), cdirf = [ul_work() '/cache_dng']; end; if ~exist('tagf', 'var'), tagf = ''; end
L = @(p) load(sprintf('%s/%s.mat', cdirf, p));
pk = @(C) cellfun(@(x) x(vv), C, 'UniformOutput', false); v = vv(1);
A = L('step3'); C3 = struct('Sref', {A.O.Sref(vv)}, 'St', {pk(A.O.St)}, 'mdb', A.O.mdb); lab = strjoin(A.O.lab(vv), '+');
B = L('step4_1'); C4.Sref = cell(1, 3); C4.St = cell(3, 8, numel(B.O.mdb)); C4.mdb = B.O.mdb;
for ib = 1:3, B = L(sprintf('step4_%d', ib)); C4.Sref{ib} = B.O.Sref(vv); C4.St(ib, :, :) = reshape(pk(B.O.St), [1 size(B.O.St)]); end
B = L('step5'); C5 = struct('Su', {B.O.Su(vv)}, 'Sm', {B.O.Sm(vv)}, 'Stu', {pk(B.O.Stu)}, 'Stm', {pk(B.O.Stm)}, 'mdb', B.O.mdb);
D3 = V.D.viemeister; D4 = V.D.dau97a_nb; D5 = V.D.dau97a_fig9; J = size(C3.Sref{1}.Aseg, 3); fms = 4 * 2 .^ (0:J-1); ndc = 60 * numel(vv);
if ~exist('pp', 'var'), pp = [412.8012 0.1027 3.655 0.0214]; end   % ID fit (c, Tm, Asat, w); dng1 by default, pass the frozen values for vset_dngf
N3 = s2g(C3.Sref, 0.5, pp(1:2)); N4 = cellfun(@(S) s2g(S, 0.6, pp(1:2)), C4.Sref, 'UniformOutput', false);
N5u = s2g(C5.Su, 0.36, pp(1:2)); N5m = s2g(C5.Sm, 0.36, pp(1:2));
cg = [2 4 8]; Aig = [1e-3 3e-3 1e-2 3e-2 0.1]; smg = exp(linspace(log(0.01), log(3), 18));
E = nan(numel(cg), numel(Aig), numel(smg), 5); T = cell(numel(cg), numel(Aig), numel(smg));
for ic = 1:numel(cg), for ia = 1:numel(Aig)
    Ai = Aig(ia); c = cg(ic); F = @(S) featg(S, Ai, c, fms, 0.05);
    X3r = F(C3.Sref); X4r = cellfun(F, C4.Sref, 'UniformOutput', false); X5u = F(C5.Su); X5m = F(C5.Sm);
    Q3 = cellfun(@(S) cov_prep2(F(S), X3r, ndc), C3.St, 'UniformOutput', false);
    Q4 = cell(size(C4.St));
    for ib = 1:3, for i = 1:size(C4.St, 2), for j = 1:size(C4.St, 3), Q4{ib, i, j} = cov_prep2(F(C4.St{ib, i, j}), X4r{ib}, ndc); end, end, end
    Q5u = cellfun(@(S) cov_prep2(F(S), X5u, ndc), C5.Stu, 'UniformOutput', false);
    Q5m = cellfun(@(S) cov_prep2(F(S), X5m, ndc), C5.Stm, 'UniformOutput', false);
    for is = 1:numel(smg)
        sm = smg(is); th = @(Qc, mdb, s2) threshold_m(cellfun(@(Q) dprime_poi(Q, s2, sm), Qc), mdb);
        t3 = arrayfun(@(i) th(Q3(i, :), C3.mdb, N3), 1:numel(D3.fm));
        t4 = zeros(3, numel(D4.fm)); for ib = 1:3, t4(ib, :) = arrayfun(@(i) th(squeeze(Q4(ib, i, :)).', C4.mdb, N4{ib}), 1:numel(D4.fm)); end
        tu = arrayfun(@(i) th(Q5u(i, :), C5.mdb, N5u), 1:numel(D5.fm)); tm = arrayfun(@(i) th(Q5m(i, :), C5.mdb, N5m), 1:numel(D5.fm));
        E(ic, ia, is, :) = [mean((t3 - D3.thr) .^ 2), mean((t4 - D4.thr) .^ 2, 2).', mean((tm - tu - D5.mean) .^ 2)];
        T{ic, ia, is} = struct('step3', t3, 'step4', t4, 'unmasked', tu, 'masking', tm - tu);
    end
end, end
obj = mean(E, 4); [m, k] = min(obj(:)); [ic, ia, is] = ind2sub(size(obj), k);
b = struct('c', cg(ic), 'Aint', Aig(ia), 'sm', smg(is));
r = struct('v', v, 'label', lab, 'fit_rms', sqrt(m), 'per_set', sqrt(squeeze(E(ic, ia, is, :))).', 'c', b.c, 'Aint', b.Aint, 'sigma_m', b.sm, 'train', T{ic, ia, is});
save('-v7', sprintf([ul_work() '/fit%s_train.mat'], tagf), 'E', 'T', 'cg', 'Aig', 'smg', 'b', 'r');
parts = {'sr', 'd400', 'd50'};
for p = 1:3
    H = L(parts{p}); Sref = H.O.Sref(vv); St = pk(H.O.St);
    F = @(S) featg(S, b.Aint, b.c, fms, H.O.seg); Xr = F(Sref); X = cellfun(F, St, 'UniformOutput', false);
    Tw = struct('sr', 0.48, 'd400', 0.4512, 'd50', 0.1012); s2h = s2g(Sref, Tw.(parts{p}), pp(1:2));
    th = arrayfun(@(i) threshold_m(cellfun(@(x) dprime_poi(cov_prep2(x, Xr, ndc), s2h, b.sm), X(i, :)), H.O.mdb), 1:numel(H.O.fm));
    r.(parts{p}) = struct('fm', H.O.fm, 'thr', th, 'data', H.O.data, 'rms', sqrt(mean((th - H.O.data) .^ 2)));
end
fprintf('v%d %-14s fit %.2f (c %g Aint %.0e sm %.3f) | SR %.1f D400 %.1f D50 %.1f | D400 2.5Hz %.1f (data %.1f) | SR 8/16/32 %s (data %s)\n', ...
    v, lab, r.fit_rms, b.c, b.Aint, b.sm, r.sr.rms, r.d400.rms, r.d50.rms, r.d400.thr(1), r.d400.data(1), sprintf('%.1f ', r.sr.thr(1:3)), sprintf('%.1f ', r.sr.data(1:3)));
fid = fopen(sprintf([ul_work() '/fit%s.json'], tagf), 'w'); fprintf(fid, '%s', jsonencode(r)); fclose(fid);
save('-v7', sprintf([ul_work() '/fit%s_grid.mat'], tagf), 'E', 'T', 'cg', 'Aig', 'smg', 's0');
