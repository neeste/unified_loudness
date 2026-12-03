function Q = uni_looks_prep(Ss, Sr, Aint, cyc, fms, seg_s)
%UNI_LOOKS_PREP  Per-channel multiple-looks observer. Channel j is split into nl_j independent looks
%   of L_j = max(1, round(cyc / (fm_j * seg_s))) segments; each look gives K = 60 features
%   ln(mean A over the look + Aint). Looks of all tokens are the samples for the token covariance C_j
%   (60 x 60). The dc block (ln dc, one look) uses tokens as samples. Returns one struct per block
%   (dc first) with dmu, C, nl, L; d' is computed by uni_looks_dprime.
[~, K, J, ns] = size(Sr.Aseg);
blk = @(X1, X0) local_blk(X1, X0);
Q = blk(log(max(Ss.dc, 1e-12)), log(max(Sr.dc, 1e-12))); Q.nl = 1; Q.L = 1; Q.isdc = true;
for j = 1:J
    L = min(ns, max(1, round(cyc / (fms(j) * seg_s)))); nl = floor(ns / L);
    f = @(S) reshape(permute(log(squeeze(mean(reshape(S.Aseg(:, :, j, 1:nl*L), size(S.Aseg, 1), K, L, nl), 3)) + Aint), [1 3 2]), [], K);
    q = blk(f(Ss), f(Sr)); q.nl = nl; q.L = L; q.isdc = false; Q(end+1) = q; %#ok<AGROW>
end
end
function q = local_blk(X1, X0)
ok = all(isfinite(X1), 1) & all(isfinite(X0), 1); X1 = X1(:, ok); X0 = X0(:, ok);
q.dmu = (mean(X1, 1) - mean(X0, 1)).';
if isempty(q.dmu), q.C = zeros(0); else, q.C = (cov(X1) + cov(X0)) / 2; end
end
