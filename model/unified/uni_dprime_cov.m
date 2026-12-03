function dp = uni_dprime_cov(Xs, Xr, sigma0, sigmam, rule, ndc)
%UNI_DPRIME_COV  Stage 6 decision on the full profile, from per-token features.
%   rule 'indep': d'^2 = sum_f dmu_f^2 / (s_f^2 + v_f)  (channels independent)
%        'cov'  : d'^2 = dmu' (S + C)^-1 dmu, S = diag internal noise, C = pooled
%                 token covariance (ideal observer; correlated channels are not
%                 double-counted). Woodbury identity, C has rank <= 2(n-1).
%        'max'  : single best feature, max_f |z_f|.
%   Features 1..60 are ln dc (internal SD sigma0), the rest ln A (sigma_m; scalar, or one value
%   per modulation channel).
if nargin < 6, ndc = 60; end   % number of leading loudness features (60 profile, 1 pooled)
ok = all(isfinite(Xs), 1) & all(isfinite(Xr), 1);
F = numel(ok);
if isscalar(sigmam), s2 = [repmat(sigma0^2, 1, ndc), repmat(sigmam^2, 1, F - ndc)];
else, s2 = [repmat(sigma0^2, 1, ndc), kron(sigmam(:).' .^ 2, ones(1, ndc))]; end   % one sigma_m per channel
Xs = Xs(:, ok); Xr = Xr(:, ok); s2 = s2(ok);
dmu = mean(Xs, 1) - mean(Xr, 1);
switch rule
    case {'indep', 'max'}
        v = (var(Xs, 0, 1) + var(Xr, 0, 1)) / 2;
        z = dmu ./ sqrt(s2 + v);
        if strcmp(rule, 'indep'), dp = sqrt(sum(z .^ 2)); else, dp = max(abs(z)); end
    case 'cov'
        ns = size(Xs, 1); nr = size(Xr, 1);
        U = [bsxfun(@minus, Xs, mean(Xs, 1)) / sqrt(2 * (ns - 1)); bsxfun(@minus, Xr, mean(Xr, 1)) / sqrt(2 * (nr - 1))].';
        Di = 1 ./ s2(:);                           % F x 1
        b = Di .* dmu(:);
        DU = bsxfun(@times, Di, U);
        K = eye(size(U, 2)) + U.' * DU;
        dp = sqrt(max(dmu(:).' * b - (U.' * b).' * (K \ (U.' * b)), 0));
end
end
