function dp = uni_dprime(NS, NR, P, task, AS, AR)
%UNI_DPRIME  Stage 6: log-scale decision with independent internal noise per channel.
%   dp = uni_dprime(NS, NR, P, task)       pooled variant
%   NS, NR : 1 x (1+J) pooled read-outs [N0, Nm(1..J)] of signal and reference
%   task   : 'loudness' uses j = 0 only; 'detect' uses all channels.
%   dp = uni_dprime([], [], P, task, AS, AR)  profile variant
%   AS, AR : K x (1+J) unpooled arrays [dc_k, A_kj]; d'^2 is summed over k and j.
%   Modulation powers are floored at P.mod_floor before the log.
if nargin >= 6 && ~isempty(AS)
    zs = profile_z(AS, AR, P);
    if strcmp(task, 'loudness'), zs = zs(:, 1); end
    zs = zs(isfinite(zs));
    dp = sqrt(sum(zs .^ 2));
    return;
end
J = numel(NS) - 1;
ls = log([NS(1), max(NS(2:end), P.mod_floor)]);
lr = log([NR(1), max(NR(2:end), P.mod_floor)]);
z = (ls - lr) ./ [P.sigma0, repmat(P.sigmam, 1, J)];
if strcmp(task, 'loudness'), z = z(1); end
z = z(isfinite(z));
dp = sqrt(sum(z .^ 2));
end

function z = profile_z(AS, AR, P)
J = size(AS, 2) - 1;
ls = log([AS(:, 1), max(AS(:, 2:end), P.mod_floor)]);
lr = log([AR(:, 1), max(AR(:, 2:end), P.mod_floor)]);
z = bsxfun(@rdivide, ls - lr, [P.sigma0, repmat(P.sigmam, 1, J)]);
end
