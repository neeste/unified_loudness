function f = matched_c_obj(C, mdl, x, S)
%MATCHED_C_OBJ  Central objective of the matched audit (c_obj_m in SuppPub3.py).
pr = ul_eval_on_cache(C, mdl, x, S);
sq = zeros(1, numel(C.ALL_K));
for q = 1:numel(C.ALL_K)
    t = C.TARGETS_8.(C.ALL_K{q}); m = isfinite(t);
    d = pr.(C.ALL_K{q})(m) - t(m);
    sq(q) = mean(d .^ 2);
end
f = sqrt(mean(sq));
end
