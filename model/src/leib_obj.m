function f = leib_obj(C, mdl, p, j, x, S)
%LEIB_OBJ  Leibold et al. (2007) RMSE after replacing parameter j by x (one-parameter refit).
p(j) = x;
[~, lb] = ul_eval_on_cache(C, mdl, p, S);
f = sqrt(mean((lb - C.LEIB_DDB) .^ 2));
end
