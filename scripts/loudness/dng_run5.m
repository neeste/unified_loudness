here = ul_root(); emp = ul_load_empirical_data(fullfile(here, 'data', 'SuppPub2.xlsx')); ph = load(fullfile(here, 'data', 'noise_phases_numpy.mat'));
peri = ul_build_gammatone_envelopes(emp.freqs_all(1:8), emp.leib_bw, struct('phases', ph, 'verbose', false)); C = ul_setup_context(peri, emp);
load([ul_work() '/dng/X.mat']);
f = @(q) dng_predict(C, X, q(1:3), struct('r', 0.1, 'Asat', 10^q(4), 'w', 10^q(5)));
q = ul_differential_evolution(@(q) ul_obj_cond_rmse(f(q), C.TARGETS_8, C.ALL_K), [1 3; 1.5 40; -2 3; -1 2; -3 0], struct('seed', 42));
[pr, lb] = f(q); [~, e, pc] = ul_score_preds(pr, C.TARGETS_8, C.ALL_K);
fprintf('group DN, Asat and w free | p %.3f sigma %.2f s0 %.3g Asat %.3g w %.3g | CLS %.2f Leib %.2f | %s\n', q(1), q(2), 10^q(3), 10^q(4), 10^q(5), e, sqrt(mean((lb - C.LEIB_DDB).^2)), sprintf('%5.2f ', cellfun(@(k) pc.(k).rmse, C.ALL_K)));
res = struct('q', q, 'rmse', e, 'leib', lb); fid = fopen([ul_work() '/dng/dng_cls5.json'], 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
