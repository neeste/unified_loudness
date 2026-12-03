function N = ul_readout_sum(s, dz)
%UL_READOUT_SUM  M0: classical summation, N = dz * sum_k s_k (channels in last dim).
sz = size(s); s2 = reshape(s, [], sz(end));
N = reshape(dz * sum(s2, 2), [sz(1:end-1), 1]);
end
