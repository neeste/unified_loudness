% Copy of am_fit_frozen.m with the DC-variance function (s2f) and its parameters (pp) settable by the caller.
% fit_eval: for variant v (index into ad_variants), grid-fit (c, Aint, sigma_m) on the five training sets
% (Viemeister, Dau 1997a 3/31/314 Hz, Dau 1997a Fig. 9 masking), moving-average window rule
% (uni_feat_cyc, covariance observer, as run_v11_fit), then held-out SR, D400, D50 at the best point.
here = ul_root(); V = uni_v2_setup(here);
S2 = jsondecode(fileread(fullfile(here, 'results', 'v2_step2_jnd.json'))); s0 = S2(strcmp({S2.rule}, 'profile log')).k;
if ~exist('cdirf', 'var'), cdirf = [ul_work() '/cache']; end; if ~exist('tagf', 'var'), tagf = ''; end
L = @(p) load(sprintf('%s/%s.mat', cdirf, p));
pk = @(C) cellfun(@(x) x{v}, C, 'UniformOutput', false);
A = L('step3'); C3 = struct('Sref', A.O.Sref{v}, 'St', {pk(A.O.St)}, 'mdb', A.O.mdb); lab = A.O.lab{v};
B = L('step4_1'); C4.Sref = cell(1, 3); C4.St = cell(3, 8, numel(B.O.mdb)); C4.mdb = B.O.mdb;
for ib = 1:3, B = L(sprintf('step4_%d', ib)); C4.Sref{ib} = B.O.Sref{v}; C4.St(ib, :, :) = reshape(pk(B.O.St), [1 size(B.O.St)]); end
B = L('step5'); C5 = struct('Su', B.O.Su{v}, 'Sm', B.O.Sm{v}, 'Stu', {pk(B.O.Stu)}, 'Stm', {pk(B.O.Stm)}, 'mdb', B.O.mdb);
D3 = V.D.viemeister; D4 = V.D.dau97a_nb; D5 = V.D.dau97a_fig9; J = size(C3.Sref.Aseg, 3); fms = 4 * 2 .^ (0:J-1); ndc = 60;
if ~exist('pp', 'var'), pp = [1947.7 0.074 1.0083 0.0050]; end; if ~exist('s2f', 'var'), s2f = @s2_dng; end; if ~exist('rr', 'var'), rr = 0.1; end; z = ul_hz2erbrate(V.cfs); zd = abs(z(:)-z(:).'); dn = struct('W', exp(-0.5*(zd/3.51).^2), 'dz', V.dz, 'p', 2.117, 's0', 3.91);   % Poisson ID parameters (c, Tm, Asat, w), intensity thread sat2/mem
N3 = s2f(C3.Sref.dc + rr, 0.5, pp, dn); N4 = cellfun(@(S) s2f(S.dc + rr, 0.6, pp, dn), C4.Sref, 'UniformOutput', false);
N5u = s2f(C5.Su.dc + rr, 0.36, pp, dn); N5m = s2f(C5.Sm.dc + rr, 0.36, pp, dn);
if ~exist('cg', 'var'), cg = [2 4 8]; end; Aig = [1e-3 3e-3 1e-2 3e-2 0.1]; smg = exp(linspace(log(0.01), log(3), 18));
E = nan(numel(cg), numel(Aig), numel(smg), 5); T = cell(numel(cg), numel(Aig), numel(smg));
for ic = 1:numel(cg), for ia = 1:numel(Aig)
    Ai = Aig(ia); c = cg(ic); F = @(S) uni_feat_cyc(S, Ai, c, fms, 0.05);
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
parts = {'sr', 'd400', 'd50'};
for p = 1:3
    H = L(parts{p}); Sref = H.O.Sref{v}; St = pk(H.O.St);
    F = @(S) uni_feat_cyc(S, b.Aint, b.c, fms, H.O.seg); Xr = F(Sref); X = cellfun(F, St, 'UniformOutput', false);
    Tw = struct('sr', 0.48, 'd400', 0.4512, 'd50', 0.1012); s2h = s2f(Sref.dc + rr, Tw.(parts{p}), pp, dn);
    th = arrayfun(@(i) threshold_m(cellfun(@(x) dprime_poi(cov_prep2(x, Xr, 60), s2h, b.sm), X(i, :)), H.O.mdb), 1:numel(H.O.fm));
    r.(parts{p}) = struct('fm', H.O.fm, 'thr', th, 'data', H.O.data, 'rms', sqrt(mean((th - H.O.data) .^ 2)));
end
fprintf('v%d %-14s fit %.2f (c %g Aint %.0e sm %.3f) | SR %.1f D400 %.1f D50 %.1f | D400 2.5Hz %.1f (data %.1f) | SR 8/16/32 %s (data %s)\n', ...
    v, lab, r.fit_rms, b.c, b.Aint, b.sm, r.sr.rms, r.d400.rms, r.d50.rms, r.d400.thr(1), r.d400.data(1), sprintf('%.1f ', r.sr.thr(1:3)), sprintf('%.1f ', r.sr.data(1:3)));
fid = fopen(sprintf([ul_work() '/fit%s_v%d.json'], tagf, v), 'w'); fprintf(fid, '%s', jsonencode(r)); fclose(fid);
save('-v7', sprintf([ul_work() '/fit%s_grid_v%d.mat'], tagf, v), 'E', 'T', 'cg', 'Aig', 'smg', 's0');
