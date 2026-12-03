"""ID fit (c, Tm, kF, kV) with per-sample vs window-mean fiber-group DN read-outs (groups fixed at the default)."""
import sys, json, numpy as np, scipy.io as sio
from scipy.optimize import minimize
R = sio.loadmat(sys.argv[1], squeeze_me=True, struct_as_record=False)['R']; h = float(R.h)
Hl = np.array([20,30,40,50,60,70.]); Ht = np.array([1.10,1.20,1.10,.80,.60,.50]); Hn = np.array([.75,.60,.60,.60,.75,.80])
fd = np.atleast_1d(R.fl_dur); fL = np.atleast_1d(R.fl_L)
FT = {40: (-0.20, 1.700, 0.82), 65: (-0.38, 0.726, 0.32), 85: (-0.31, 1.442, 0.26)}
Fd = np.array([[FT[l][2] * (min(T, FT[l][1]) / FT[l][1]) ** FT[l][0] for l in fL] for T in fd])
vL = np.atleast_1d(R.vm_L).astype(float); VS = {'quiet': 0.89, 'LP': 0.93, 'HP': 1.01}
Vd = {k: 10*np.log10(1 + 10**((-3 + (s - 1)*(vL - 30))/10)) for k, s in VS.items()}
def info(O, mode):
    Y = [O.Y1, O.Y2] if mode == 'ps' else [O.Y1w, O.Y2w]; out = 0
    for y in Y:
        y = np.asarray(y, float)
        if y.ndim == 3: y = y[..., None]
        S = (np.log(y[:, :, 1, :]) - np.log(y[:, :, 0, :])) / h; out = out + np.mean(np.sum(S**2 * y[:, :, 0, :], 0), -1)
    return out
def wf(j): return 10*np.log10(10**(j/10) - 1)
res = {}
for mode in sys.argv[2].split(','):
    I = dict(t=info(R.ht, mode), n=info(R.hn, mode), f=[info(R.fl[i], mode) for i in range(len(fd))], v={'quiet': info(R.vm_q, mode), 'LP': info(R.vm_lp, mode), 'HP': info(R.vm_hp, mode)})
    def preds(c, Tm, kF, kV):
        j = lambda I_, T: 1/np.sqrt(c * T*Tm/(T+Tm) * np.maximum(I_, 1e-300))
        return np.r_[j(I['t'], .8), j(I['n'], .5)], kF*np.array([j(I['f'][i], fd[i]) for i in range(len(fd))]), {k: kV*j(I['v'][k], .16) for k in VS}
    def score(pH, pF, pV):
        return np.mean((np.log(pH)-np.log(np.r_[Ht,Hn]))**2) + np.mean((np.log(pF)-np.log(Fd))**2) + np.mean(np.concatenate([np.log(pV[k])-np.log(Vd[k]) for k in VS])**2)
    best = None
    for x0 in ([np.log(1000), np.log(0.1), 0, 0], [np.log(100), np.log(0.05), 0, 0], [np.log(1e4), np.log(0.3), 0, 0]):
        r = minimize(lambda q: score(*preds(*np.exp(q))), x0, method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-10, maxiter=4000))
        if best is None or r.fun < best.fun: best = r
    e = np.exp(best.x); pH, pF, pV = preds(*e)
    rms = [np.sqrt(np.mean((pH-np.r_[Ht,Hn])**2)), np.sqrt(np.mean((pF-Fd)**2)), np.sqrt(np.mean(np.concatenate([pV[k]-Vd[k] for k in VS])**2))]
    sF = [np.polyfit(np.log10(fd[fd <= 0.2]), np.log10(pF[fd <= 0.2, k]), 1)[0] for k in range(3)]
    dd = {x: wf(pV[x])[-1] - wf(pV['quiet'])[-1] for x in VS}
    res[mode] = dict(params=e.tolist(), obj=best.fun, rms=rms, H=pH.tolist(), F=pF.tolist(), F_slope=sF, pen=dd, V={k: pV[k].tolist() for k in VS}, Vdata={k: Vd[k].tolist() for k in VS}, vL=vL.tolist(), Fdata=Fd.tolist(), fd=fd.tolist(), fL=fL.tolist(), Hl=Hl.tolist(), Ht=Ht.tolist(), Hn=Hn.tolist())
    print('%s obj %.4f | RMS H %.2f F %.2f V %.2f | c %.1f Tm %.3f kF %.3f kV %.3f | tone %s | noise %s | Fl slope %s | HP %.1f LP %.1f'
          % (mode, best.fun, *rms, *e, ' '.join('%.2f' % v for v in pH[:6]), ' '.join('%.2f' % v for v in pH[6:]), ' '.join('%.2f' % v for v in sF), dd['HP'], dd['LP']))
json.dump(res, open(sys.argv[1].replace('.mat', '.json'), 'w'), indent=1)
