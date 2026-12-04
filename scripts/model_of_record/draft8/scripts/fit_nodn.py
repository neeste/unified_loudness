"""ID fit without the fiber-group DN (Eq. 6). Reads work/id/nodn_{h,f,v}.mat (id_prof_nodn.m).
Groups: y1 = x1 = Ar/(1+Ar/Asat), y2 = w Ar, Ar = max(L0,0) + r. Read-out 'ps' (window mean of per-sample x_g)
or 'wm' (x_g of the window-mean rate). Same objective, per-study scales and data as fit_ps3.py."""
import os, sys, json, numpy as np, scipy.io as sio
from scipy.optimize import minimize
WORK = os.environ.get('UL_WORK', '/tmp/work'); SFX = os.environ.get('NODN_SFX', '')
L = lambda p: sio.loadmat(os.path.join(WORK, 'id', 'nodn_%s%s.mat' % (p, SFX)), squeeze_me=True, struct_as_record=False)['R']
RH, RF, RV = L('h'), L('f'), L('v'); h = float(RH.h); AS = list(np.atleast_1d(RH.AS)); RR = list(np.atleast_1d(RH.RR))
Hl = np.array([20,30,40,50,60,70.]); Ht = np.array([1.10,1.20,1.10,.80,.60,.50]); Hn = np.array([.75,.60,.60,.60,.75,.80])
fd = np.atleast_1d(RF.fl_dur); fL = np.atleast_1d(RF.fl_L)
FT = {40: (-0.20, 1.700, 0.82), 65: (-0.38, 0.726, 0.32), 85: (-0.31, 1.442, 0.26)}
Fd = np.array([[FT[l][2] * (min(T, FT[l][1]) / FT[l][1]) ** FT[l][0] for l in fL] for T in fd])
vL = np.atleast_1d(RV.vm_L).astype(float); VS = {'quiet': 0.89, 'LP': 0.93, 'HP': 1.01}
Vd = {k: 10*np.log10(1 + 10**((-3 + (s - 1)*(vL - 30))/10)) for k, s in VS.items()}
def groups(O, asat, r, mode):
    P = np.asarray(O.P, float); X = np.asarray(O.X, float)
    if P.ndim == 3: P = P[..., None]
    X = X.reshape(P.shape + (len(AS), len(RR))); ia, ir = AS.index(asat), RR.index(r); A = P + r
    x1 = X[..., ia, ir] if mode == 'ps' else A / (1 + A / asat)
    return x1, A
def info2(O, asat, r, mode):
    """Return (I1, I2): info of group 1 and of the unweighted A (group 2 info = w I2)."""
    out = []
    for y in groups(O, asat, r, mode):
        S = (np.log(y[:, :, 1, :]) - np.log(y[:, :, 0, :])) / h; out.append(np.mean(np.sum(S**2 * y[:, :, 0, :], 0), -1))
    return out
def wf(j): return 10*np.log10(10**(j/10) - 1)
def fit(asat, r, mode, w=None, TmFix=None, g1=1.0):
    I2 = dict(t=info2(RH.ht, asat, r, mode), n=info2(RH.hn, asat, r, mode), f=[info2(RF.fl[i], asat, r, mode) for i in range(len(fd))],
              v={'quiet': info2(RV.vm_q, asat, r, mode), 'LP': info2(RV.vm_lp, asat, r, mode), 'HP': info2(RV.vm_hp, asat, r, mode)})
    def preds(c, Tm, kF, kV, ww):
        I = lambda a: g1 * a[0] + ww * a[1]
        j = lambda a, T: 1/np.sqrt(c * T*Tm/(T+Tm) * np.maximum(I(a), 1e-300))
        return np.r_[j(I2['t'], .8), j(I2['n'], .5)], kF*np.array([j(I2['f'][i], fd[i]) for i in range(len(fd))]), {k: kV*j(I2['v'][k], .16) for k in VS}
    def score(pH, pF, pV):
        return np.mean((np.log(pH)-np.log(np.r_[Ht,Hn]))**2) + np.mean((np.log(pF)-np.log(Fd))**2) + np.mean(np.concatenate([np.log(pV[k])-np.log(Vd[k]) for k in VS])**2)
    def unpack(q):
        e = np.exp(q); i = 0
        if TmFix is None: c, Tm = e[0], e[1]; i = 2
        else: c, Tm = e[0], TmFix; i = 1
        kF, kV = e[i], e[i+1]; ww = w if w is not None else e[i+2]
        return c, Tm, kF, kV, ww
    best = None
    starts = [[np.log(1000), np.log(0.1)], [np.log(100), np.log(0.05)], [np.log(1e4), np.log(0.3)]]
    for s in starts:
        x0 = (s if TmFix is None else s[:1]) + [0, 0] + ([] if w is not None else [np.log(0.005)])
        rr = minimize(lambda q: score(*preds(*unpack(q))), x0, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-11, maxiter=8000, maxfev=16000))
        if best is None or rr.fun < best.fun: best = rr
    c, Tm, kF, kV, ww = unpack(best.x); pH, pF, pV = preds(c, Tm, kF, kV, ww)
    rms = [np.sqrt(np.mean((pH-np.r_[Ht,Hn])**2)), np.sqrt(np.mean((pF-Fd)**2)), np.sqrt(np.mean(np.concatenate([pV[k]-Vd[k] for k in VS])**2))]
    sF = [np.polyfit(np.log10(fd[fd <= 0.2]), np.log10(pF[fd <= 0.2, k]), 1)[0] for k in range(3)]
    dd = {x: wf(pV[x])[-1] - wf(pV['quiet'])[-1] for x in VS}
    return dict(Asat=asat, r=r, mode=mode, c=c, Tm=Tm, cTm=c*Tm, kF=kF, kV=kV, w=ww, obj=best.fun, rms=rms, H=pH.tolist(), F=pF.tolist(), F_slope=sF,
                pen=dd, V={k: pV[k].tolist() for k in VS}, Vdata={k: Vd[k].tolist() for k in VS}, vL=vL.tolist(), Fdata=Fd.tolist(), fd=fd.tolist(), fL=fL.tolist())
def line(d):
    return ('Asat %-6g r %.2f %s w %-8.5f obj %.4f | RMS H %.2f F %.2f V %.2f | c %.1f Tm %.4f cTm %.1f kF %.3f kV %.3f | slopes %s | HP %.1f LP %.1f'
            % (d['Asat'], d['r'], d['mode'], d['w'], d['obj'], *d['rms'], d['c'], d['Tm'], d['cTm'], d['kF'], d['kV'], ' '.join('%.2f' % v for v in d['F_slope']), d['pen']['HP'], d['pen']['LP']))
if __name__ == '__main__':
    out = {'grid': [], 'free_w': []}
    for mode in ('ps', 'wm'):
        for a in (0.5, 1.0083, 2):
            for w in (0.0025, 0.005, 0.01):
                d = fit(a, 0.1, mode, w); out['grid'].append(d); print(line(d), flush=True)
    for mode in ('ps', 'wm'):
        for a in AS:
            d = fit(a, 0.1, mode); out['free_w'].append(d); print('free', line(d), flush=True)
    json.dump(out, open(os.path.join(WORK, 'id', 'fit_nodn.json'), 'w'), indent=1)
