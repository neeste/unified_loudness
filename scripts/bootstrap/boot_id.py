"""Bootstrap CIs for the intensity-discrimination parameters (c, Tm, kF, kV, Asat, w).
Resamples the data points within each study (Houtsma tone+noise, Florentine, Viemeister) with replacement,
refits c, Tm, kF, kV at each of the 9 Asat x w grid profiles, and keeps the best profile.
usage: python3 boot_id.py <dir with ps_a*_w*.mat> <B> <out.json> [profile glob] [T_m fixed, s]
With the glob ps_a1.0083_w0.005.mat (Table S2), A_sat and w are fixed and only c, T_m, kF, kV are refitted.
Table S2 also fixes T_m = 0.0743 s (log c and log T_m correlate at -0.97), so only c*T_m, kF, kV are refitted."""
import sys, glob, re, json, numpy as np, scipy.io as sio
from scipy.optimize import minimize
D, B, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
PAT = sys.argv[4] if len(sys.argv) > 4 else 'ps_a*_w*.mat'   # 'ps_a1.0083_w0.005.mat' fixes Asat and w at the frozen values
TMFIX = float(sys.argv[5]) if len(sys.argv) > 5 else None     # fix T_m (s); then the product c*T_m, kF, kV are refitted
Hl = np.array([20,30,40,50,60,70.]); Ht = np.array([1.10,1.20,1.10,.80,.60,.50]); Hn = np.array([.75,.60,.60,.60,.75,.80])
VS = {'quiet': 0.89, 'LP': 0.93, 'HP': 1.01}
def info(O):
    out = 0
    for y in [O.Y1, O.Y2]:
        y = np.asarray(y, float)
        if y.ndim == 3: y = y[..., None]
        S = (np.log(y[:, :, 1, :]) - np.log(y[:, :, 0, :])) / R.h; out = out + np.mean(np.sum(S**2 * y[:, :, 0, :], 0), -1)
    return out
P = []
for f in sorted(glob.glob(D + '/' + PAT)):
    a, w = map(float, re.findall(r'ps_a([\d.]+)_w([\d.]+)\.mat', f)[0])
    R = sio.loadmat(f, squeeze_me=True, struct_as_record=False)['R']
    fd = np.atleast_1d(R.fl_dur).astype(float); fL = np.atleast_1d(R.fl_L)
    FT = {40: (-0.20, 1.700, 0.82), 65: (-0.38, 0.726, 0.32), 85: (-0.31, 1.442, 0.26)}
    Fd = np.array([[FT[l][2] * (min(T, FT[l][1]) / FT[l][1]) ** FT[l][0] for l in fL] for T in fd])
    vL = np.atleast_1d(R.vm_L).astype(float)
    Vd = np.concatenate([10*np.log10(1 + 10**((-3 + (s - 1)*(vL - 30))/10)) for s in VS.values()])
    IH = np.r_[info(R.ht), info(R.hn)]; TH = np.r_[np.full(6, .8), np.full(6, .5)]
    IF = np.array([info(R.fl[i]) for i in range(len(fd))]); TF = np.repeat(fd[:, None], IF.shape[1], 1)
    IV = np.concatenate([info(O) for O in (R.vm_q, R.vm_lp, R.vm_hp)]); TV = np.full(IV.size, .16)
    P.append(dict(a=a, w=w, IH=IH, TH=TH, IF=IF.ravel(), TF=TF.ravel(), IV=IV, TV=TV))
yH = np.log(np.r_[Ht, Hn]); yF = np.log(Fd.ravel()); yV = np.log(Vd)
def lj(I, T, c, Tm): return -0.5*np.log(c * T*Tm/(T+Tm) * np.maximum(I, 1e-300))
def fit(p, iH, iF, iV, x0):
    def sc(q):
        if TMFIX is not None: q = np.r_[q[0] - np.log(TMFIX), np.log(TMFIX), q[1:]]   # q[0] = log(c*T_m)
        c, Tm = np.exp(q[:2])
        return (np.mean((lj(p['IH'][iH], p['TH'][iH], c, Tm) - yH[iH])**2)
                + np.mean((q[2] + lj(p['IF'][iF], p['TF'][iF], c, Tm) - yF[iF])**2)
                + np.mean((q[3] + lj(p['IV'][iV], p['TV'][iV], c, Tm) - yV[iV])**2))
    if TMFIX is not None and len(x0) == 4: x0 = np.r_[x0[0] + x0[1], x0[2:]]
    r = minimize(sc, x0, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-12, maxiter=6000))
    q = r.x if TMFIX is None else np.r_[r.x[0] - np.log(TMFIX), np.log(TMFIX), r.x[1:]]
    return r.fun, q
nH, nF, nV = yH.size, yF.size, yV.size
X0 = [np.log(1000), np.log(0.1), 0, 0]
full = [fit(p, np.arange(nH), np.arange(nF), np.arange(nV), X0) for p in P]
k0 = int(np.argmin([f[0] for f in full])); x = full[k0][1]
est = dict(c=float(np.exp(x[0])), Tm=float(np.exp(x[1])), kF=float(np.exp(x[2])), kV=float(np.exp(x[3])), Asat=P[k0]['a'], w=P[k0]['w'], obj=float(full[k0][0]))
print('full fit', est, flush=True)
rng = np.random.default_rng(20261203); S = []
for b in range(B):
    iH, iF, iV = rng.integers(0, nH, nH), rng.integers(0, nF, nF), rng.integers(0, nV, nV)
    fs = [fit(p, iH, iF, iV, full[k][1]) for k, p in enumerate(P)]
    k = int(np.argmin([f[0] for f in fs])); q = fs[k][1]
    S.append([np.exp(q[0]), np.exp(q[1]), np.exp(q[2]), np.exp(q[3]), P[k]['a'], P[k]['w']])
    if (b+1) % 50 == 0: print(b+1, flush=True)
S = np.array(S); names = ['c', 'Tm', 'kF', 'kV', 'Asat', 'w']
ci = {n: [float(v) for v in np.percentile(S[:, i], [2.5, 50, 97.5])] for i, n in enumerate(names)}
grid = {f"{a:g},{w:g}": int(np.sum((S[:, 4] == a) & (S[:, 5] == w))) for a, w in sorted({(p['a'], p['w']) for p in P})}
json.dump(dict(B=B, seed=20261203, estimate=est, ci95=ci, grid_counts=grid, cTm_ci95=[float(v) for v in np.percentile(S[:, 0]*S[:, 1], [2.5, 50, 97.5])], corr_log_c_Tm=(None if TMFIX is not None else float(np.corrcoef(np.log(S[:, 0]), np.log(S[:, 1]))[0, 1])), Tm_fixed=TMFIX), open(out, 'w'), indent=1)
for n in names: print(n, est[n], ci[n])
print(grid)
