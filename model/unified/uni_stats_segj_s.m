function S = uni_stats_segj_s(St, Ai, cyc, fms, seg)
%UNI_STATS_SEGJ_S  Struct wrapper of uni_stats_segj (fields mu, v).
[S.mu, S.v] = uni_stats_segj(St, Ai, cyc, fms, seg);
end
