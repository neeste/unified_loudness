function s2 = s2_dng(dc, T, pp, dn)
%S2_DNG  Poisson variance of ln A_k when each fiber group passes through DN (own group pool, one s0)
%   before spike generation. Diagonal (same-CF) Jacobian only. pp = [c Tm Asat w], dn = struct(W, dz, p, s0).
A = max(mean(dc, 1), 1e-9); A = A(:); Te = T * pp(2) / (T + pp(2));
x = {A ./ (1 + A / pp(3)), pp(4) * A}; g = {1 ./ (1 + A / pp(3)), ones(size(A))}; I = 0;
for k = 1:2
    E = dn.dz * (dn.W * x{k}); y = x{k} .* ((x{k} + dn.s0) ./ (E + dn.s0)) .^ (dn.p - 1);
    J = 1 + (dn.p - 1) * (x{k} ./ (x{k} + dn.s0) - dn.dz * x{k} ./ (E + dn.s0));
    I = I + (g{k} .* J) .^ 2 .* y;
end
s2 = (1 ./ (pp(1) * Te * I)).';
end
