function X = uni_feat_looks(St, Aint, cyc, fms, seg_s)
%UNI_FEAT_LOOKS  Multiple-looks features, one row per token. Channel j is split into independent,
%   non-overlapping looks of L_j = max(1, round(cyc / (fm_j * seg_s))) segments (one look of the
%   whole window when L_j >= ns); the feature of a look is ln(mean A over the look + Aint).
%   Columns: ln dc (K), then for each channel its looks (K columns per look). The covariance
%   observer on this vector sums d'^2 over looks when looks are independent.
[n, K, J, ns] = size(St.Aseg);
cols = {log(max(St.dc, 1e-12))};
for j = 1:J
    L = min(ns, max(1, round(cyc / (fms(j) * seg_s)))); nl = floor(ns / L);
    for l = 1:nl
        A = mean(St.Aseg(:, :, j, (l-1)*L + (1:L)), 4);   % n x K
        cols{end+1} = log(A + Aint); %#ok<AGROW>
    end
end
X = [cols{:}];
end
