function out = ul_bench_metrics(C, mdl, p, S, pt)
%UL_BENCH_METRICS  Table S2 metrics for one model at fixed parameters (no fitting).
%   Returns r, rmse, bic_48, bic_30, bic_380, tone errors, per-condition
%   RMSE, the Leibold zero-refit RMSE and predictions.
[pr, lb] = ul_eval_on_cache(C, mdl, p, S);
[r, e, pc, n] = ul_score_preds(pr, C.TARGETS_8, C.ALL_K);
out.pred = pr; out.r = r; out.rmse = e; out.per_cond = pc; out.n = n;
n_curves = numel(C.ALL_K) * 8;
out.bic_48 = n_curves * log(e^2) + mdl.k * log(n_curves);
out.bic_30 = 30 * log(e^2) + mdl.k * log(30);
out.bic_380 = n * log(e^2) + mdl.k * log(n);
[out.tone_sone_pct, out.tone_db_rmse, out.tone_sone_by_freq] = ul_tone_rmse_for_readout(C, mdl, p, pt);
out.leib0_pred = lb;
out.leib0_rmse = sqrt(mean((lb - C.LEIB_DDB) .^ 2));
end
