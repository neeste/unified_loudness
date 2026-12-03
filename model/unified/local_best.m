function b = local_best(f)
%LOCAL_BEST  Best (c, Aint, sigma_m) of a run_v11_fit grid file.
G = load(f); obj = mean(G.E, 4); [~, k] = min(obj(:)); [ic, ia, is] = ind2sub(size(obj), k);
b = struct('c', G.cg(ic), 'Aint', G.Aig(ia), 'sm', G.smg(is), 's0', G.s0);
end
