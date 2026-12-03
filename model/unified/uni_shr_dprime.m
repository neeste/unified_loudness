function dp = uni_shr_dprime(Q, sigma0, sigmam, lam, gam)
%UNI_SHR_DPRIME  d'^2 = dmu' (S + (1 - lam) U U' + lam T)^-1 dmu. T is block diagonal (uni_shr_prep),
%   S = diag(sigma0^2 for dc, sigmam^2 / L^gam for a look of L segments). lam = 1 gives independent
%   looks and channels; lam = 0 the raw (rank-deficient) sample covariance. B = S + lam T is
%   inverted block by block, the low-rank part by the Woodbury identity.
if nargin < 5, gam = 1; end
y = zeros(size(Q.dmu)); W = zeros(size(Q.U));
for b = 1:numel(Q.blk)
    k = Q.blk(b).idx; if isempty(k), continue; end
    if Q.blk(b).isdc, s2 = sigma0^2; else, s2 = sigmam^2 / Q.blk(b).L ^ gam; end
    R = chol(lam * Q.blk(b).T + s2 * eye(numel(k)));
    y(k) = R \ (R' \ Q.dmu(k)); W(k, :) = R \ (R' \ Q.U(k, :));
end
d2 = Q.dmu' * y;
if lam < 1
    uy = Q.U' * y; M = eye(size(Q.U, 2)) / (1 - lam) + Q.U' * W;
    d2 = d2 - uy' * (M \ uy);
end
dp = sqrt(max(d2, 0));
end
