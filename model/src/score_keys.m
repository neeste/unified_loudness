function [r, e] = score_keys(C, mdl, p, S, keys)
%SCORE_KEYS  Pooled r and RMSE of a parameter set on a subset of conditions.
pr = ul_eval_on_cache(C, mdl, p, S);
[r, e] = ul_score_preds(pr, C.TARGETS_8, keys);
end
