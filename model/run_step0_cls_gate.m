%RUN_STEP0_CLS_GATE  Validation step 0: does the lowpass loudness channel keep the CLS fit?
%   Replaces the 0.12 to 0.38 s time average of SuppPub3.py with a
%   first-order lowpass loudness channel (time constant tau0) per CF, pools
%   it across CF with NEA (Eq. 2) at every time sample, and takes the peak
%   (or the mean) of pooled short-term loudness as the loudness of each
%   stimulus. Periphery: published v14 (Table S1a). Only w0 is refit, for
%   each tau0 on a grid. Gate: shared RMSE within the 1.68-dB listener
%   reference (M1a reference with the time average: 1.60 dB).
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src')); addpath(fullfile(here, 'unified'));
if ~exist('tau_grid', 'var'), tau_grid = [0.005 0.010 0.020 0.050 0.100 0.200 0.500]; end
if ~exist('reads', 'var'), reads = {'max', 'mean'}; end
J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
emp = ul_load_empirical_data(fullfile(here, 'data', 'SuppPub2.xlsx'));
ph = load(fullfile(here, 'data', 'noise_phases_numpy.mat'));
peri = ul_build_gammatone_envelopes(emp.freqs_all(1:8), emp.leib_bw, struct('phases', ph, 'verbose', false));
C = ul_setup_context(peri, emp);
pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', C.cfs, C.u_clamp8);
REF_SE = 1.68;

res = struct('tau0', {}, 'read', {}, 'w0', {}, 'rmse', {}, 'r', {}, 'leib0', {}, 'per_cond', {});
fprintf('\nStep 0 CLS gate (380 cells; M1a with time average: 1.60 dB, w0 = 0.619)\n');
fprintf('%8s %5s | %6s %6s %6s %6s | %s\n', 'tau0 ms', 'read', 'w0', 'RMSE', 'r', 'Leib0', 'per-condition RMSE (BTq BT1 UWq UW1 UW20 UW100)');
for it = 1:numel(tau_grid)
    P = uni_params('tau0', tau_grid(it));
    X = uni_cls_cache(C, pt, P);
    for ir = 1:numel(reads)
        how = reads{ir};
        obj = @(w) ul_obj_cond_rmse(uni_cls_predict(C, X, w, how), C.TARGETS_8, C.ALL_K);
        w = ul_differential_evolution(obj, [0 1.3], struct('seed', 42));
        [pr, lb] = uni_cls_predict(C, X, w, how);
        [r, e, pc] = ul_score_preds(pr, C.TARGETS_8, C.ALL_K);
        l0 = sqrt(mean((lb - C.LEIB_DDB) .^ 2));
        pcs = cellfun(@(k) pc.(k).rmse, C.ALL_K);
        res(end+1) = struct('tau0', tau_grid(it), 'read', how, 'w0', w, 'rmse', e, 'r', r, 'leib0', l0, 'per_cond', pcs); %#ok<SAGROW>
        fprintf('%8.1f %5s | %6.3f %6.2f %+6.3f %6.2f | %s\n', 1000*tau_grid(it), how, w, e, r, l0, sprintf('%5.2f ', pcs));
    end
end
best = min([res.rmse]);
verdict = {'FAILED', 'PASSED'};
fprintf('\nBest shared RMSE %.2f dB; gate (<= %.2f dB) %s\n', best, REF_SE, verdict{1 + (best <= REF_SE)});
for ir = 1:numel(reads)
    sel = strcmp({res.read}, reads{ir});
    ok = [res(sel).tau0]; ok = ok([res(sel).rmse] <= REF_SE);
    if isempty(ok), fprintf('  %s read-out: no tau0 passes\n', reads{ir});
    else, fprintf('  %s read-out: passes for tau0 >= %.0f ms on this grid\n', reads{ir}, 1000*min(ok)); end
end
if ~exist(fullfile(here, 'results'), 'dir'), mkdir(fullfile(here, 'results')); end
fid = fopen(fullfile(here, 'results', 'step0_cls_gate.json'), 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);

