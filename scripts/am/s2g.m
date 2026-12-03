function s2 = s2g(Sc, T, pp)
%S2G  Poisson variance of ln y per CF and group: 1 / (c T_eff y), groups concatenated. pp = [c Tm].
Te = T * pp(2) / (T + pp(2)); s2 = [];
for g = 1:numel(Sc), s2 = [s2, 1 ./ (pp(1) * Te * max(mean(Sc{g}.dc, 1), 1e-9))]; end
end
