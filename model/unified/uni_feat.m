function X = uni_feat(St, Aint)
%UNI_FEAT  Per-token feature matrix (ntok x F) for the covariance-aware decision:
%   [ln dc_k (60), ln(A_kj + Aint) for all CF k and channels j], NaN where excluded.
rq = St.raw_q; n = size(rq, 1);
X = [log(max(rq(:, :, 1), 1e-12)), reshape(log(rq(:, :, 2:end) + Aint), n, [])];
end
