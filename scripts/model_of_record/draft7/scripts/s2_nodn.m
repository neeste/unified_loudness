function s2 = s2_nodn(dc, T, pp, dn)
%S2_NODN  Poisson variance of the DC (window-mean) rate read-out per channel WITHOUT the fiber-group DN (Eq. 6):
%   information I = sum_g (dx_g/dA)^2 / x_g * ... in the form (g_k)^2 x_k with x1 = A/(1+A/Asat), x2 = w A,
%   g1 = 1/(1+A/Asat), g2 = 1 (log-derivative weights as in s2_dng with J = 1). dn is unused.
A = max(mean(dc, 1), 1e-9); A = A(:); Te = T * pp(2) / (T + pp(2));
x = {A ./ (1 + A / pp(3)), pp(4) * A}; g = {1 ./ (1 + A / pp(3)), ones(size(A))}; I = 0;
for k = 1:2, I = I + g{k} .^ 2 .* x{k}; end
s2 = (1 ./ (pp(1) * Te * I)).';
end
