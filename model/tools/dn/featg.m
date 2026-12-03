function X = featg(Sc, Aint, cyc, fms, seg)
%FEATG  uni_feat_cyc on each group's stats, concatenated with all DC features first.
K = 60; D = {}; M = {};
for g = 1:numel(Sc), Xg = uni_feat_cyc(Sc{g}, Aint, cyc, fms, seg); D{g} = Xg(:, 1:K); M{g} = Xg(:, K+1:end); end
X = [D{:}, M{:}];
end
