function g = prof_g(Alo, Ahi, h, rule)
%PROF_G  JND (up to a constant) of an optimal observer over independent CF channels.
%   Alo, Ahi : 60 x L per-channel values at L and L+h dB
%   rule 'log'    : fixed noise on ln A_k  -> d'_k per dB = d ln A_k / dL
%   rule 'poisson': variance ~ A_k         -> d'_k per dB = (dA_k/dL) / sqrt(A_k)
g = zeros(1, size(Alo, 2));
for i = 1:size(Alo, 2)
    a = Alo(:, i); b = Ahi(:, i);
    ok = a > 1e-3 * max(a);
    switch rule
        case 'log', d = (log(b(ok)) - log(a(ok))) / h;
        case 'poisson', d = ((b(ok) - a(ok)) / h) ./ sqrt(sqrt(a(ok) .* b(ok)));
    end
    g(i) = 1 / sqrt(sum(d .^ 2));
end
end
