here = ul_root(); J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
emp = ul_load_empirical_data(fullfile(here, 'data', 'SuppPub2.xlsx'));
ph = load(fullfile(here, 'data', 'noise_phases_numpy.mat'));
peri = ul_build_gammatone_envelopes(emp.freqs_all(1:8), emp.leib_bw, struct('phases', ph, 'verbose', false));
C = ul_setup_context(peri, emp);
pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', C.cfs, C.u_clamp8);
if exist([ul_work() '/dng/X.mat'], 'file'), load([ul_work() '/dng/X.mat']); else, X = dn_cache(C, pt, uni_params('tau0', 0.005), 8); save('-v7', [ul_work() '/dng/X.mat'], 'X'); end
G = struct('r', 0.1, 'Asat', 1.0083, 'w', 0.0050);
sc = @(pr, lb) [nan, sqrt(mean((lb - C.LEIB_DDB).^2))];
q0 = [2.117 3.51 0.592];
[pr, lb] = dn_predict(C, X, q0, 'inst'); [~, e] = ul_score_preds(pr, C.TARGETS_8, C.ALL_K); fprintf('combined-rate DN (current): CLS %.2f Leib %.2f\n', e, sqrt(mean((lb - C.LEIB_DDB).^2)));
[pr, lb] = dng_predict(C, X, q0, G); [~, e] = ul_score_preds(pr, C.TARGETS_8, C.ALL_K); fprintf('group DN, zero refit: CLS %.2f Leib %.2f\n', e, sqrt(mean((lb - C.LEIB_DDB).^2))); fflush(stdout);
f = @(q) dng_predict(C, X, q, G);
q = ul_differential_evolution(@(q) ul_obj_cond_rmse(f(q), C.TARGETS_8, C.ALL_K), [1 3; 1.5 40; -2 3], struct('seed', 42));
[pr, lb] = f(q); [~, e, pc] = ul_score_preds(pr, C.TARGETS_8, C.ALL_K);
fprintf('group DN refit | p %.3f sigma %.2f s0 %.3g | CLS %.2f Leib %.2f | %s\n', q(1), q(2), 10^q(3), e, sqrt(mean((lb - C.LEIB_DDB).^2)), sprintf('%5.2f ', cellfun(@(k) pc.(k).rmse, C.ALL_K)));
res = struct('q', q, 'rmse', e, 'leib', lb, 'pred', pr); fid = fopen([ul_work() '/dng/dng_cls.json'], 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
