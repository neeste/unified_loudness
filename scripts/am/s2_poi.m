function s2 = s2_poi(dc, T, pp)
%S2_POI  Poisson variance of ln A_k for the two-fiber-group rule of the intensity thread:
%   counts c T_eff x, x1 = A/(1 + A/Asat) (S = 1/(1 + A/Asat)), x2 = w A (S = 1);
%   var(ln A) = 1 / (c T_eff (x1 S1^2 + x2)). pp = [c Tm Asat w]; dc: ntok x 60 reference DC means.
A = max(mean(dc, 1), 1e-9); Te = T * pp(2) / (T + pp(2));
s2 = 1 ./ (pp(1) * Te * (A ./ (1 + A / pp(3)) .^ 3 + pp(4) * A));
end
