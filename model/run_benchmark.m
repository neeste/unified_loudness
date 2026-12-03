%RUN_BENCHMARK  MATLAB/Octave port of SuppPub3.py Part A (Table S2 benchmark).
%   Fits the 13-parameter pure-tone periphery (Eq. 1), then fits the nine
%   central read-outs on the shared periphery (380 CLS cells, 250 Hz to
%   4 kHz), computes the Table S2 metrics (r, shared RMSE, BIC_eff,
%   BTNRH-to-UW and UW-to-BTNRH transfer, Leibold zero-refit and
%   one-parameter refit), and repeats the fits with a matched periphery per
%   model (Table S2 "Match" column).
%
%   Options (set as variables before calling, defaults shown):
%     xlsx_path    = 'data/SuppPub2.xlsx'
%     phase_mode   = 'numpy'   % 'numpy': NumPy noise phases (exact stimuli)
%                              % 'native': phases drawn here (new noise tokens)
%     periph_mode  = 'fit'     % 'fit': refit the periphery as SuppPub3.py does
%                              % 'python': take the periphery from json_path
%     do_matched   = true      % run the matched-periphery audit
%     json_path    = 'reference/v14_250Hz_4kHz_benchmark.json' (for comparison)
%     out_path     = 'results/benchmark_matlab.json'
%
%   Not ported here (see README): cluster bootstrap, LOFO CV, Dau-loop
%   diagnostic, 1-s convergence check, 6-kHz Part B, figures, SuppPub4.py.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src'));
if ~exist('xlsx_path', 'var'), xlsx_path = fullfile(here, 'data', 'SuppPub2.xlsx'); end
if ~exist('phase_mode', 'var'), phase_mode = 'numpy'; end
if ~exist('periph_mode', 'var'), periph_mode = 'fit'; end
if ~exist('do_matched', 'var'), do_matched = true; end
if ~exist('json_path', 'var'), json_path = fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json'); end
if ~exist('out_path', 'var'), out_path = fullfile(here, 'results', 'benchmark_matlab.json'); end
t_all = tic;

emp = ul_load_empirical_data(xlsx_path);
if strcmp(phase_mode, 'numpy')
    phases = load(fullfile(here, 'data', 'noise_phases_numpy.mat'));
else
    ul_rng_state(2026); phases = [];
end
fprintf('Building 60-channel gammatone envelopes (noise phases: %s)...\n', phase_mode);
peri = ul_build_gammatone_envelopes(emp.freqs_all(1:8), emp.leib_bw, struct('phases', phases, 'verbose', false));
C = ul_setup_context(peri, emp);
JREF = [];
if exist(json_path, 'file'), JREF = jsondecode(fileread(json_path)); end

% ---------------------------------------------------------------------------
% A.1 13-parameter pure-tone periphery (3 alternating cycles, as in SuppPub3.py)
% ---------------------------------------------------------------------------
dn_bounds = [1 3; 1.5 40; -2 3];
if strcmp(periph_mode, 'python')
    th_8 = JREF.periph13_250Hz_4kHz.params(:).';
    fprintf('Periphery taken from %s\n', json_path);
else
    fprintf('Fitting the 13-parameter pure-tone periphery (250 Hz to 4 kHz)...\n');
    th_8 = [0.0 0.15 -0.25 0.05 0.85 0.06 0.014 -0.003 -1.6e-5 1.0e-6 0.48 1.25 -1.0];
    p3_8 = [1.95 5.5 0.65];
    for cyc = 1:3
        t_obj = @(th) periph_tone_obj(C, th, p3_8);
        th_8 = ul_minimize_bounded(t_obj, th_8, C.bounds_13);
        ptc = ul_unpack_p13(th_8, C.cfs, C.u_clamp8);
        Sf = ul_compute_sbar_mfb(C, ptc, 8, false);
        m2c = C.models(7);
        dn_obj = @(x) ul_obj_cond_rmse(ul_eval_on_cache(C, m2c, x, Sf), C.TARGETS_8, C.ALL_K);
        p3_8 = ul_minimize_bounded(dn_obj, p3_8, dn_bounds);
        fprintf('  cycle %d: tone log-RMSE %.5f, M2c objective %.4f dB\n', cyc, t_obj(th_8), dn_obj(p3_8));
    end
end
PT = ul_unpack_p13(th_8, C.cfs, C.u_clamp8);
fprintf('Computing time-averaged rates and MFB powers on the shared periphery...\n');
S = ul_compute_sbar_mfb(C, PT, 8, true);
G8 = 10 .^ (th_8(1) + th_8(2)*log10(C.FREQS_8/1000) + th_8(3)*log10(C.FREQS_8/1000).^2 + th_8(4)*log10(C.FREQS_8/1000).^3);
fprintf('  G(250..4k) = %s\n', mat2str(round(G8*1000)/1000));

% ---------------------------------------------------------------------------
% A.2 Nine-model benchmark on the shared periphery
% ---------------------------------------------------------------------------
fprintf('\n%-21s | k |      r  RMSE  BIC48 | Tone%%  TdB | BT->UW UW->BT | Leib0 Leib1\n', 'Model');
bench = struct();
for i = 1:numel(C.models)
    mdl = C.models(i);
    p_opt = fit_model(C, mdl, S, C.ALL_K);
    o = ul_bench_metrics(C, mdl, p_opt, S, PT);
    p_bt = fit_model(C, mdl, S, C.BT_K);
    [~, o.bt_to_uw_rmse] = score_keys(C, mdl, p_bt, S, C.UW_K);
    p_uw = fit_model(C, mdl, S, C.UW_K);
    [~, o.uw_to_bt_rmse] = score_keys(C, mdl, p_uw, S, C.BT_K);
    if mdl.leib_pidx > 0
        j = mdl.leib_pidx;
        l1 = @(x) leib_obj(C, mdl, p_opt, j, x, S);
        [xl, o.leib1_rmse] = ul_minimize_bounded(l1, p_opt(j), mdl.bounds(j, :));
        o.leib1_p = xl;
    else
        o.leib1_rmse = o.leib0_rmse; o.leib1_p = [];
    end
    o.params = p_opt; o.k = mdl.k;
    o = rmfield(o, 'pred');
    bench.(ul_valid_name(mdl.name)) = o;
    fprintf('%-21s | %d | %+6.3f %5.2f %6.2f | %5.1f %4.2f | %6.2f %6.2f | %5.2f %5.2f\n', mdl.name, mdl.k, ...
        o.r, o.rmse, o.bic_48, o.tone_sone_pct, o.tone_db_rmse, o.bt_to_uw_rmse, o.uw_to_bt_rmse, o.leib0_rmse, o.leib1_rmse);
end

% ---------------------------------------------------------------------------
% A.3 Matched 13-parameter periphery per model
% ---------------------------------------------------------------------------
matched = struct();
if do_matched
    fprintf('\nMatched-periphery audit\n');
    for i = 1:numel(C.models)
        mdl = C.models(i); key = ul_valid_name(mdl.name);
        p_cur = bench.(key).params;
        if strcmp(mdl.name, 'M2c_DivNorm_Eq2')
            matched.(key) = struct('rmse', bench.(key).rmse, 'r', bench.(key).r, ...
                'leib0_rmse', bench.(key).leib0_rmse, 'params', p_cur);
        else
            th_m = th_8;
            for cyc = 1:2
                t_obj_m = @(th) matched_tone_obj(C, mdl, th, p_cur);
                th_m = ul_minimize_bounded(t_obj_m, th_m, C.bounds_13);
                pt_m = ul_unpack_p13(th_m, C.cfs, C.u_clamp8);
                S_m = ul_compute_sbar_mfb(C, pt_m, 8, mdl.need_mfb);
                if mdl.k > 0
                    c_obj = @(x) matched_c_obj(C, mdl, x, S_m);
                    p_cur = ul_minimize_bounded(c_obj, p_cur, mdl.bounds);
                end
            end
            [pr_m, lb_m] = ul_eval_on_cache(C, mdl, p_cur, S_m);
            [r_m, e_m] = ul_score_preds(pr_m, C.TARGETS_8, C.ALL_K);
            matched.(key) = struct('rmse', e_m, 'r', r_m, ...
                'leib0_rmse', sqrt(mean((lb_m - C.LEIB_DDB) .^ 2)), 'params', p_cur, 'periph13', th_m);
        end
        fprintf('  %-21s: shared %.2f -> matched %.2f dB (Leib0 %.2f dB)\n', mdl.name, ...
            bench.(key).rmse, matched.(key).rmse, matched.(key).leib0_rmse);
    end
end

% ---------------------------------------------------------------------------
% Comparison with the SuppPub3.py run and Table S2 (v14)
% ---------------------------------------------------------------------------
TS2 = ul_table_s2_v14();
fprintf('\nTable S2 comparison (this port vs. Table S2 v14 in SuppPub1.md)\n');
fprintf('%-21s %13s %13s %13s %13s %13s %13s\n', 'Model', 'Shared', 'Match', 'BIC48', 'BT->UW', 'UW->BT', 'Leib0 / Leib1');
names = fieldnames(bench);
for i = 1:numel(names)
    b = bench.(names{i}); t = TS2.(names{i});
    mr = NaN; if isfield(matched, names{i}), mr = matched.(names{i}).rmse; end
    fprintf('%-21s %5.2f (%5.2f) %5.2f (%5.2f) %5.1f (%5.1f) %5.2f (%5.2f) %5.2f (%5.2f) %4.2f/%4.2f (%4.2f/%4.2f)\n', names{i}, ...
        b.rmse, t.shared, mr, t.match, b.bic_48, t.bic48, b.bt_to_uw_rmse, t.bt2uw, b.uw_to_bt_rmse, t.uw2bt, ...
        b.leib0_rmse, b.leib1_rmse, t.leib0, t.leib1);
end
fprintf('(values in parentheses: Table S2 v14)\n');

results = struct('periph13', th_8, 'phase_mode', phase_mode, 'periph_mode', periph_mode, ...
    'models_shared', bench, 'models_matched', matched, 'runtime_s', toc(t_all));
if ~exist(fileparts(out_path), 'dir'), mkdir(fileparts(out_path)); end
fid = fopen(out_path, 'w'); fprintf(fid, '%s', jsonencode(results)); fclose(fid);
fprintf('\nSaved %s (%.0f s)\n', out_path, toc(t_all));
