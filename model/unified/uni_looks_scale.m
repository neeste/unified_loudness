function scl = uni_looks_scale(St, cyc, fms, seg_s)
%UNI_LOOKS_SCALE  Internal-noise variance scale per uni_feat_looks column when the noise is added per
%   segment (independent, variance sigma^2 per segment): a look of L segments has variance sigma^2 / L.
%   dc columns get 1. Same column order as uni_feat_looks.
[~, K, J, ns] = size(St.Aseg);
s = {ones(1, K)};
for j = 1:J
    L = min(ns, max(1, round(cyc / (fms(j) * seg_s)))); nl = floor(ns / L);
    s{end+1} = repmat(1 / L, 1, K * nl); %#ok<AGROW>
end
scl = [s{:}];
end
