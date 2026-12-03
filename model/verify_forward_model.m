%VERIFY_FORWARD_MODEL  Check the MATLAB/Octave forward model against SuppPub3.py.
%   Evaluates every model at the parameters that SuppPub3.py fitted (read
%   from its results JSON) and compares the resulting metrics with the
%   values stored in that JSON. No fitting is done here, so differences
%   reflect only the port of the forward model (filterbank, Eq. 1, read-outs,
%   tone-match inversion). Needs the NumPy noise phases for an exact check.
%
%   Set before running (defaults shown):
%     xlsx_path   = 'data/SuppPub2.xlsx';
%     json_path   = 'reference/v14_250Hz_4kHz_benchmark.json';
%     phases_path = 'data/noise_phases_numpy.mat';

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'src'));
if ~exist('xlsx_path', 'var'), xlsx_path = fullfile(here, 'data', 'SuppPub2.xlsx'); end
if ~exist('json_path', 'var'), json_path = fullfile(here, 'reference', 'v14_250Hz_4kHz_benchmark.json'); end
if ~exist('phases_path', 'var'), phases_path = fullfile(here, 'data', 'noise_phases_numpy.mat'); end

J = jsondecode(fileread(json_path));
emp = ul_load_empirical_data(xlsx_path);
P = load(phases_path);
fprintf('Building gammatone envelopes (NumPy noise phases)...\n');
peri = ul_build_gammatone_envelopes(emp.freqs_all(1:8), emp.leib_bw, struct('phases', P, 'verbose', false));
C = ul_setup_context(peri, emp);

th = J.periph13_250Hz_4kHz.params(:).';
pt = ul_unpack_p13(th, C.cfs, C.u_clamp8);
fprintf('Computing time-averaged rates and MFB powers...\n');
S = ul_compute_sbar_mfb(C, pt, 8, true);

fields = {'r', 'rmse', 'bic_48', 'bic_30', 'tone_sone_pct', 'tone_db_rmse', 'leib0_rmse', 'leib1_rmse'};
fprintf('\nForward-model check at SuppPub3.py fitted parameters (shared periphery)\n');
fprintf('%-21s %7s %7s %7s %7s %7s | %s\n', 'Model', 'RMSE', 'r', 'BIC48', 'Leib0', 'Leib1', 'max |MATLAB - Python| over all metrics and cell predictions');
maxdiff_all = 0;
for i = 1:numel(C.models)
    mdl = C.models(i);
    key = ul_valid_name(mdl.name);
    Jm = J.models_shared_250Hz_4kHz.(key);
    p = Jm.params(:).';
    o = ul_bench_metrics(C, mdl, p, S, pt);
    if mdl.leib_pidx > 0 && ~isempty(Jm.leib1_p)
        p1 = p; p1(mdl.leib_pidx) = Jm.leib1_p;
        [~, lb1] = ul_eval_on_cache(C, mdl, p1, S);
        o.leib1_rmse = sqrt(mean((lb1 - C.LEIB_DDB) .^ 2));
    else
        o.leib1_rmse = o.leib0_rmse;
    end
    d = zeros(1, numel(fields));
    for q = 1:numel(fields), d(q) = abs(o.(fields{q}) - Jm.(fields{q})); end
    d(end+1) = max(abs(o.leib0_pred(:) - Jm.leib0_pred(:)));
    md = max(d);
    maxdiff_all = max(maxdiff_all, md);
    fprintf('%-21s %7.4f %+7.4f %7.3f %7.4f %7.4f | %.2e\n', mdl.name, o.rmse, o.r, o.bic_48, o.leib0_rmse, o.leib1_rmse, md);
end
fprintf('\nLargest absolute difference from SuppPub3.py: %.2e\n', maxdiff_all);
