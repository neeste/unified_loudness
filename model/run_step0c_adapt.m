%RUN_STEP0C_ADAPT  Step 0 gate for the adaptation variant (stage after Eq. 1).
%   y = s (1+g) / (1 + g a/s), a = lowpass(s, tau_a); steady state unchanged.
%   Two read-outs: mean of pooled short-term loudness (tau0 = 5 ms) and
%   peak with tau0 = 200 ms. Only w0 is refit. Gate: shared RMSE <= 1.68 dB.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src')); addpath(fullfile(here, 'unified'));
if ~exist('g_grid', 'var'), g_grid = [0 0.5 1 2 4]; end
if ~exist('tau_a', 'var'), tau_a = 0.050; end
J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
emp = ul_load_empirical_data(fullfile(here, 'data', 'SuppPub2.xlsx'));
ph = load(fullfile(here, 'data', 'noise_phases_numpy.mat'));
peri = ul_build_gammatone_envelopes(emp.freqs_all(1:8), emp.leib_bw, struct('phases', ph, 'verbose', false));
C = ul_setup_context(peri, emp);
pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', C.cfs, C.u_clamp8);
cfgs = {'mean', 0.005; 'max', 0.200};
res = struct('g', {}, 'tau_a', {}, 'read', {}, 'tau0', {}, 'w0', {}, 'rmse', {}, 'leib0', {}, 'per_cond', {});
fprintf('\nStep 0c: adaptation after Eq. 1 (tau_a = %.0f ms)\n', 1000*tau_a);
fprintf('%5s %5s %6s | %6s %6s %6s | %s\n', 'g', 'read', 'tau0', 'w0', 'RMSE', 'Leib0', 'BTq BT1 UWq UW1 UW20 UW100');
for ig = 1:numel(g_grid)
    for ic = 1:size(cfgs, 1)
        P = uni_params('tau0', cfgs{ic, 2}, 'adapt_g', g_grid(ig), 'tau_a', tau_a);
        X = uni_cls_cache(C, pt, P);
        how = cfgs{ic, 1};
        obj = @(w) ul_obj_cond_rmse(uni_cls_predict(C, X, w, how), C.TARGETS_8, C.ALL_K);
        w = ul_differential_evolution(obj, [0 1.3], struct('seed', 42));
        [pr, lb] = uni_cls_predict(C, X, w, how);
        [~, e, pc] = ul_score_preds(pr, C.TARGETS_8, C.ALL_K);
        pcs = cellfun(@(k) pc.(k).rmse, C.ALL_K);
        res(end+1) = struct('g', g_grid(ig), 'tau_a', tau_a, 'read', how, 'tau0', cfgs{ic, 2}, 'w0', w, 'rmse', e, ...
            'leib0', sqrt(mean((lb - C.LEIB_DDB).^2)), 'per_cond', pcs); %#ok<SAGROW>
        fprintf('%5.1f %5s %4.0fms | %6.3f %6.2f %6.2f | %s\n', g_grid(ig), how, 1000*cfgs{ic, 2}, w, e, res(end).leib0, sprintf('%5.2f ', pcs));
    end
end
fid = fopen(fullfile(here, 'results', sprintf('step0c_adapt_tau%03d.json', round(1000*tau_a))), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
