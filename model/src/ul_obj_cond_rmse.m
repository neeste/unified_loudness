function f = ul_obj_cond_rmse(pr, targets, keys, fidx)
%UL_OBJ_COND_RMSE  Fitting objective of SuppPub3.py: sqrt of the mean over
%   conditions of the per-condition mean squared error (each condition
%   weighted equally, not each cell).
if nargin < 4, fidx = 1:size(targets.(keys{1}), 1); end
sq = zeros(1, numel(keys));
for q = 1:numel(keys)
    p = pr.(keys{q})(fidx, :); t = targets.(keys{q})(fidx, :);
    m = isfinite(p) & isfinite(t);
    sq(q) = mean((p(m) - t(m)) .^ 2);
end
f = sqrt(mean(sq));
end
