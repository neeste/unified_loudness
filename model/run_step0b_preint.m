%RUN_STEP0B_PREINT  Step 0 gate for the revised stage 4a: intensity integration before Eq. 1.
%   tau_pre on a grid; post-compression loudness channel tau0 = 5 ms with
%   the mean read-out (accepted read-out for loudness tasks). Only w0 is refit.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src')); addpath(fullfile(here, 'unified'));
if ~exist('pre_grid', 'var'), pre_grid = [0 0.002 0.005 0.010 0.020 0.050 0.100 0.200]; end
J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
emp = ul_load_empirical_data(fullfile(here, 'data', 'SuppPub2.xlsx'));
ph = load(fullfile(here, 'data', 'noise_phases_numpy.mat'));
peri = ul_build_gammatone_envelopes(emp.freqs_all(1:8), emp.leib_bw, struct('phases', ph, 'verbose', false));
C = ul_setup_context(peri, emp);
pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', C.cfs, C.u_clamp8);
res = struct('tau_pre', {}, 'w0', {}, 'rmse', {}, 'leib0', {}, 'per_cond', {});
fprintf('\nStep 0b: intensity integration before Eq. 1 (mean read-out, tau0 = 5 ms)\n');
fprintf('%8s | %6s %6s %6s | %s\n', 'tau_pre', 'w0', 'RMSE', 'Leib0', 'BTq BT1 UWq UW1 UW20 UW100');
for ip = 1:numel(pre_grid)
    P = uni_params('tau0', 0.005, 'tau_pre', pre_grid(ip));
    X = uni_cls_cache(C, pt, P);
    obj = @(w) ul_obj_cond_rmse(uni_cls_predict(C, X, w, 'mean'), C.TARGETS_8, C.ALL_K);
    w = ul_differential_evolution(obj, [0 1.3], struct('seed', 42));
    [pr, lb] = uni_cls_predict(C, X, w, 'mean');
    [~, e, pc] = ul_score_preds(pr, C.TARGETS_8, C.ALL_K);
    pcs = cellfun(@(k) pc.(k).rmse, C.ALL_K);
    res(end+1) = struct('tau_pre', pre_grid(ip), 'w0', w, 'rmse', e, 'leib0', sqrt(mean((lb - C.LEIB_DDB).^2)), 'per_cond', pcs); %#ok<SAGROW>
    fprintf('%6.0f ms | %6.3f %6.2f %6.2f | %s\n', 1000*pre_grid(ip), w, e, res(end).leib0, sprintf('%5.2f ', pcs));
end
fid = fopen(fullfile(here, 'results', 'step0b_preint.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
