function s = ul_periph_rate(env, L_spl, pt)
%UL_PERIPH_RATE  Eq. (1): memoryless compression and rate nonlinearity.
%   s = ul_periph_rate(env, L_spl, pt) applies the level-dependent
%   compression to each envelope sample, then the rate function
%   s = (10^(E/10)/I0 + 1)^alpha - 1.
%   env is channels x time (60 x T), or N x 60 when its last dimension is 60
%   (the same broadcasting rule as periph_rate() in SuppPub3.py).
if size(env, ndims(env)) == 60 && size(env, 1) ~= 60
    G = pt.G; a = pt.a; b = pt.b; c = pt.c;            % row vectors
else
    G = pt.G(:); a = pt.a(:); b = pt.b(:); c = pt.c(:); % column vectors
end
amp = max(bsxfun(@times, env, G) * 10^(L_spl/20), 1e-12);
L_env = min(20*log10(amp), 150);
r = sqrt(max(b.^2 - 4*a.*c, 1e-12));
u = min(max(bsxfun(@rdivide, bsxfun(@plus, bsxfun(@times, 2*c, L_env), b), r), -0.9999), 0.9999);
C_int = (2 ./ r) .* atanh(min(max(b ./ r, -0.9999), 0.9999));
E_in = bsxfun(@minus, C_int, bsxfun(@times, 2 ./ r, atanh(u)));
E_lo = bsxfun(@rdivide, L_env, a);
E = E_lo;
pos = L_env > 0;
E(pos) = E_in(pos);
s = (10 .^ (E / 10) / pt.I0 + 1) .^ pt.alpha - 1;
end
