function Q = uni_shr_prep(Ss, Sr, Aint, cyc, fms, seg_s)
%UNI_SHR_PREP  Joint multiple-looks observer with a shrinkage covariance (see uni_shr_dprime).
%   Features as uni_feat_looks (one row per token): ln dc (60), then for each channel its looks
%   (60 CFs per look). Stores dmu, the low-rank sample covariance factor U (C = U U'), and a block
%   target: for each look, the within-look covariance across CFs of its channel, estimated with the
%   channel's looks of all tokens as samples (identical for all looks of a channel); for dc, the
%   token covariance of ln dc.
[~, K, J, ns] = size(Sr.Aseg);
Xs = uni_feat_looks(Ss, Aint, cyc, fms, seg_s); Xr = uni_feat_looks(Sr, Aint, cyc, fms, seg_s);
ok = all(isfinite(Xs), 1) & all(isfinite(Xr), 1);
blk = {}; col = K;
blk{1} = struct('idx', find(ok(1:K)), 'T', local_cov(Xs(:, 1:K), Xr(:, 1:K), ok(1:K)), 'isdc', true, 'L', 1);
for j = 1:J
    L = min(ns, max(1, round(cyc / (fms(j) * seg_s)))); nl = floor(ns / L);
    okj = ok(col + (1:K));
    rs = cell2mat(arrayfun(@(l) Xs(:, col + (l-1)*K + (1:K)), (1:nl).', 'UniformOutput', false));
    rr = cell2mat(arrayfun(@(l) Xr(:, col + (l-1)*K + (1:K)), (1:nl).', 'UniformOutput', false));
    T = local_cov(rs, rr, okj);
    for l = 1:nl
        blk{end+1} = struct('idx', col + (l-1)*K + find(okj), 'T', T, 'isdc', false, 'L', L); %#ok<AGROW>
    end
    col = col + nl * K;
end
% re-index columns to the ok-compressed feature vector
map = zeros(1, numel(ok)); map(ok) = 1:nnz(ok);
for b = 1:numel(blk), blk{b}.idx = map(blk{b}.idx); end
Q.blk = [blk{:}];
Xs = Xs(:, ok); Xr = Xr(:, ok); n1 = size(Xs, 1); n0 = size(Xr, 1);
Q.dmu = (mean(Xs, 1) - mean(Xr, 1)).';
Q.U = [bsxfun(@minus, Xs, mean(Xs, 1)) / sqrt(2 * (n1 - 1)); bsxfun(@minus, Xr, mean(Xr, 1)) / sqrt(2 * (n0 - 1))].';
end
function T = local_cov(A, B, ok)
A = A(:, ok); B = B(:, ok);
if isempty(A), T = zeros(0); else, T = (cov(A) + cov(B)) / 2; end
end
