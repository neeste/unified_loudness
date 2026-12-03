function A = uni_profile_peak(env, Lgrid, pt, cfs, P)
%UNI_PROFILE_PEAK  Per-CF peak of the loudness channel at each level (profile variant).
%   A is 60 x numel(Lgrid).
Q = P; Q.mod_cfs = [];
A = zeros(60, numel(Lgrid));
for il = 1:numel(Lgrid)
    R = uni_frontend(uni_rate(env, Lgrid(il), pt, Q), 4000, cfs, Q);
    A(:, il) = R.pk;
end
end
