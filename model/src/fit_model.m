function p = fit_model(C, mdl, S, keys)
%FIT_MODEL  Fit a central read-out by differential evolution (fit_model_8 in SuppPub3.py).
if mdl.k == 0, p = zeros(1, 0); return; end
obj = @(x) ul_obj_cond_rmse(ul_eval_on_cache(C, mdl, x, S), C.TARGETS_8, keys);
p = ul_differential_evolution(obj, mdl.bounds, struct('seed', 42, 'maxiter', 40, 'popsize', 6, 'tol', 1.5e-3));
end
