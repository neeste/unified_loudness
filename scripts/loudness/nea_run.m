here = ul_root(); J = jsondecode(fileread(fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json')));
emp = ul_load_empirical_data(fullfile(here, 'data', 'SuppPub2.xlsx'));
ph = load(fullfile(here, 'data', 'noise_phases_numpy.mat'));
peri = ul_build_gammatone_envelopes(emp.freqs_all(1:8), emp.leib_bw, struct('phases', ph, 'verbose', false));
C = ul_setup_context(peri, emp);
pt = ul_unpack_p13(J.periph13_250Hz_4kHz.params(:).', C.cfs, C.u_clamp8);
tms = [0.02 0.05 0.2]; X = nea_cache(C, pt, uni_params('tau0', 0.005), tms);
res = struct('targets', C.TARGETS_8, 'L', C.L_EVAL, 'leib_data', C.LEIB_DDB, 'tms', tms, 'runs', {{}});
if ~exist('outf', 'var'), outf = fullfile(ul_work(), 'nea.json'); end
if ~exist('cf', 'var'), cf = {0, 'meanN'; 0, 'meandB'; 0, 'pooled'; 1, 'meanN'; 2, 'meanN'; 3, 'meanN'; -1, 'meanN'; -1, 'meandB'}; end
for i = 1:size(cf, 1)
    f = @(w) nea_predict(C, X, w, cf{i, 1}, cf{i, 2}, tms);
    w = ul_differential_evolution(@(w) ul_obj_cond_rmse(f(w), C.TARGETS_8, C.ALL_K), [0 1.3], struct('seed', 42));
    [pr, lb, Nk] = f(w); [~, e, pc] = ul_score_preds(pr, C.TARGETS_8, C.ALL_K);
    % token spread of the quarter-octave noise loudness (dB of N, SD across tokens, mean over freq/level)
    sdq = mean(reshape(std(10 * log10(max(Nk.BT_qoct, 1e-12)), 0, 2), 1, []));
    fprintf('mx %2d %-6s | w0 %.3f RMSE %.2f Leib0 %.2f | %s | token SD qoct %.2f dB(N)\n', cf{i, 1}, cf{i, 2}, w, e, sqrt(mean((lb - C.LEIB_DDB).^2)), sprintf('%5.2f ', cellfun(@(k) pc.(k).rmse, C.ALL_K)), sdq); fflush(stdout);
    res.runs{end+1} = struct('cfg', {{'mx', cf{i, 1}, 'tok', cf{i, 2}}}, 'w0', w, 'rmse', e, 'pred', pr, 'leib', lb, 'tokSD', sdq);
end
fid = fopen(outf, 'w'); fprintf(fid, '%s', jsonencode(res)); fclose(fid);
