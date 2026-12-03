function St = uni_stats_floor(St, Aint, floor0)
%UNI_STATS_FLOOR  Recompute token statistics with an additive internal envelope-power floor.
%   Modulation read-outs become ln(A + Aint) instead of ln(max(A, floor0)):
%   a modulation-independent internal noise that limits sensitivity when the
%   carrier has little intrinsic envelope power (tonal and narrowband carriers).
%   The loudness channel (column 1) is unchanged. Needs St.raw_p, St.raw_q.
if nargin < 3, floor0 = 1e-12; end
rp = St.raw_p; rq = St.raw_q;
lp = [log(max(rp(:, 1), 1e-12)), log(max(rp(:, 2:end) + Aint, floor0))];
lq = cat(3, log(max(rq(:, :, 1), 1e-12)), log(max(rq(:, :, 2:end) + Aint, floor0)));
lq(isnan(lq)) = NaN;
St.mu = mean(lp, 1); St.var = var(lp, 0, 1);
K = size(rq, 2); J1 = size(rq, 3);
St.mu_k = reshape(mean(lq, 1), K, J1); St.var_k = reshape(var(lq, 0, 1), K, J1);
end
