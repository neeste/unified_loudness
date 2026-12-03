function th = threshold_m(dp, mdb)
%THRESHOLD_M  Modulation depth (dB) where d' first reaches 1 (linear interpolation).
k = find(dp >= 1, 1);
if isempty(k), th = 0; elseif k == 1, th = mdb(1);
else, th = mdb(k-1) + (1 - dp(k-1)) / (dp(k) - dp(k-1)) * (mdb(k) - mdb(k-1)); end
end
