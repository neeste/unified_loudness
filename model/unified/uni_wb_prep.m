function Q = uni_wb_prep(Xs, Xr, ndc, scl)
%UNI_WB_PREP  Mean difference and low-rank pooled token covariance C = U U' (Woodbury form) for
%   uni_wb_dprime. Columns that are not finite in either set are dropped.
ok = all(isfinite(Xs), 1) & all(isfinite(Xr), 1);
isdc = false(1, numel(ok)); isdc(1:ndc) = true;
Xs = Xs(:, ok); Xr = Xr(:, ok); ns = size(Xs, 1); nr = size(Xr, 1);
Q.dmu = (mean(Xs, 1) - mean(Xr, 1)).';
Q.U = [bsxfun(@minus, Xs, mean(Xs, 1)) / sqrt(2 * (ns - 1)); bsxfun(@minus, Xr, mean(Xr, 1)) / sqrt(2 * (nr - 1))].';
Q.isdc = isdc(ok).';
if nargin < 4 || isempty(scl), scl = ones(1, numel(ok)); end
Q.scl = scl(ok).';   % internal-noise variance scale (uni_looks_scale)
end
