function [A, N0] = uni_profile_and_pooled(env, Lgrid, V, win)
%UNI_PROFILE_AND_POOLED  Per-CF mean loudness channel (60 x L) and pooled mean loudness (1 x L).
P = V.P; P.mod_cfs = [];
A = zeros(60, numel(Lgrid)); N0 = zeros(1, numel(Lgrid));
for il = 1:numel(Lgrid)
    R = uni_frontend(uni_rate(env, Lgrid(il), V.pt, P), 4000, V.cfs, P, win);
    A(:, il) = R.dc;
    N0(il) = uni_pool_loudness(R.Ns, R.Mx, V.dz, P.w0, 'mean', win);
end
end
