"""Bootstrap CIs for the AM parameters (n_c, Aint, sigma_m) on the frozen fit grid.
Resamples the data points within each of the five training sets with replacement and refits on the grid,
using the per-point thresholds stored by am_fit_frozen.m (fitFROZEN_grid_v1.mat).
usage: python3 boot_am.py fitFROZEN_grid_v1.mat am_data.json B out.json"""
import sys, json, numpy as np, scipy.io as sio
M = sio.loadmat(sys.argv[1], squeeze_me=True, struct_as_record=False); d = json.load(open(sys.argv[2])); B = int(sys.argv[3])
cg, Aig, smg, T = M['cg'], M['Aig'], M['smg'], M['T']
data = [np.array(d['vm_thr']), *np.array(d['nb_thr']), np.array(d['f9_mean'])]
shp = T.shape
# residuals R[s]: (grid points, points in set s)
R = [np.empty((T.size, len(x))) for x in data]
for g, t in enumerate(T.ravel()):
    pred = [np.asarray(t.step3), *np.asarray(t.step4), np.asarray(t.masking)]
    for s in range(5): R[s][g] = pred[s] - data[s]
def best(idx):
    obj = np.mean([np.mean(R[s][:, idx[s]]**2, 1) for s in range(5)], 0)
    return np.unravel_index(np.argmin(obj), shp), np.sqrt(obj.min())
k0, r0 = best([np.arange(len(x)) for x in data])
est = dict(n_c=float(cg[k0[0]]), Aint=float(Aig[k0[1]]), sigma_m=float(smg[k0[2]]), rms=float(r0))
rng = np.random.default_rng(20261203); S = []
for b in range(B):
    k, _ = best([rng.integers(0, len(x), len(x)) for x in data]); S.append([cg[k[0]], Aig[k[1]], smg[k[2]]])
S = np.array(S); names = ['n_c', 'Aint', 'sigma_m']
ci = {n: [float(v) for v in np.percentile(S[:, i], [2.5, 50, 97.5], method='inverted_cdf')] for i, n in enumerate(names)}
cnt = {n: {f'{v:g}': int(np.sum(S[:, i] == v)) for v in g} for i, (n, g) in enumerate(zip(names, (cg, Aig, smg)))}
json.dump(dict(B=B, seed=20261203, estimate=est, ci95=ci, counts=cnt, grid=dict(n_c=cg.tolist(), Aint=Aig.tolist(), sigma_m=smg.tolist())), open(sys.argv[4], 'w'), indent=1)
print(est); print(ci); print(cnt)
