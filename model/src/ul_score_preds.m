function [r_all, e_all, pc, n] = ul_score_preds(pr, targets, keys)
%UL_SCORE_PREDS  Pooled correlation and RMSE (dB) over the finite cells of the listed conditions.
al = []; tl = []; pc = struct();
for q = 1:numel(keys)
    k = keys{q};
    p = pr.(k); t = targets.(k);
    m = isfinite(p) & isfinite(t);
    pc.(k).rmse = sqrt(mean((p(m) - t(m)) .^ 2));
    if std(p(m)) > 1e-6, cc = corrcoef(p(m), t(m)); pc.(k).r = cc(1, 2); else, pc.(k).r = 0; end
    pc.(k).n = sum(m(:));
    al = [al; p(m)]; tl = [tl; t(m)]; %#ok<AGROW>
end
if std(al) > 1e-6, cc = corrcoef(al, tl); r_all = cc(1, 2); else, r_all = 0; end
e_all = sqrt(mean((al - tl) .^ 2));
n = numel(al);
end
