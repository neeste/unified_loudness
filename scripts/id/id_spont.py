"""Poisson-only internal noise for intensity discrimination (no category or Ekman term).
Information per CF channel from spike counts: d'^2 = sum_k (dx_k/dL)^2 / var_k, var_k = x_k / (c T_eff)
(x_k = count rate of the channel's fibers), i.e. JND = 1/sqrt(c T_eff sum_k S_k^2 x_k), S_k = d ln x_k / dL.
Count variables x:
  'A'      : rate profile A_k (Eq. 1 rate, tau0 lowpass, window mean), one non-saturating fiber group
  'spec'   : DN specific loudness n_k (Eq. 3 summands)
  'pooledN': one pooled count proportional to N (sum of n_k)
  'drive'  : one pooled count proportional to sum_k A_k
  'sat2'   : two fiber groups per CF, all Poisson: high-SR x1 = A/(1 + A/Asat) and low-SR x2 = w A
             (params c, Asat, w); information from both groups adds.
T_eff = T ('full') or T Tm/(T + Tm) ('mem', adds Tm).
Data and per-study scales as in id_joint.py (Houtsma reference; Florentine and Viemeister scaled)."""
import sys, os
WORK = os.environ.get('UL_WORK', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'work'))
RSP = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
import sys, os, json, numpy as np, scipy.io as sio
from scipy.optimize import minimize
P1 = sio.loadmat(os.path.join(WORK, '/id/id_profiles.mat'.lstrip('/')), squeeze_me=True, struct_as_record=False)
P4 = sio.loadmat(os.path.join(WORK, '/id/id_profiles4.mat'.lstrip('/')), squeeze_me=True, struct_as_record=False)
R1, R4, Q, dz = P1['R'], P4['R'], P1['Q'], float(P1['dz']); L1 = np.atleast_1d(R1.L).astype(float); h = float(R4.h)
W = np.exp(-0.5 * (Q.zdist / Q.sig) ** 2)
def spec(A):
    A = np.maximum(A, 1e-12); E = dz * (W @ A); return dz * A * ((A + Q.s0) / (np.maximum(E, 1e-12) + Q.s0)) ** (Q.p - 1)
def dns(x, s0):
    x = np.maximum(x, 1e-12); E = dz * (W @ x); return x * ((x + s0) / (np.maximum(E, 1e-12) + s0)) ** (Q.p - 1)
WL = np.exp(-0.5 * (Q.zdist / 3.49) ** 2)
def dnsL(x):
    x = np.maximum(x, 1e-12); E = dz * (WL @ x); return x * ((x + 0.19) / (np.maximum(E, 1e-12) + 0.19)) ** (2.216 - 1)
def arr_grid(prof):   # 60 x L x tok -> A at L, A at L+dL via grid (use central gradient later)
    prof = np.asarray(prof, float); return prof[..., None] if prof.ndim == 2 else prof
def arr_h(prof):
    prof = np.asarray(prof, float); return prof[..., None] if prof.ndim == 3 else prof
Hl = np.array([20,30,40,50,60,70.]); Ht = np.array([1.10,1.20,1.10,.80,.60,.50]); Hn = np.array([.75,.60,.60,.60,.75,.80])
fd = np.atleast_1d(R4.fl_dur); fL = np.atleast_1d(R4.fl_L)
FT = {40: (-0.20, 1.700, 0.82), 65: (-0.38, 0.726, 0.32), 85: (-0.31, 1.442, 0.26)}
Fd = np.array([[FT[l][2] * (min(T, FT[l][1]) / FT[l][1]) ** FT[l][0] for l in fL] for T in fd])
vL = np.atleast_1d(R4.vm_L).astype(float); VS = {'quiet': 0.89, 'LP': 0.93, 'HP': 1.01}
Vd = {k: 10*np.log10(1 + 10**((-3 + (s - 1)*(vL - 30))/10)) for k, s in VS.items()}
def xfun(kind, A, par):
    if kind == 'A': return [A]
    if kind == 'spec': return [spec(A)]
    if kind == 'pooledN': return [np.array([spec(A).sum()])]
    if kind == 'drive': return [np.array([dz * A.sum()])]
    if kind == 'sat2': Asat, w = par; return [A / (1 + A / Asat), w * A]
    if kind == 'dng':   # DN applied to each fiber group, each normalized by its own group's pooled rate
        Asat, w = par; return [dns(A / (1 + A / Asat), Q.s0), dns(w * A, w * Q.s0)]
    if kind == 'dng1':  # same, one s0 for both groups
        Asat, w = par; return [dns(A / (1 + A / Asat), Q.s0), dns(w * A, Q.s0)]
    if kind == 'dngs':  # dng1 with spontaneous rate RSP added to A before the groups (both groups, low-SR scaled by w)
        Asat, w = par; Ar = A + RSP; return [dns(Ar / (1 + Ar / Asat), Q.s0), dns(w * Ar, Q.s0)]
    if kind == 'dngsf':  # as dngs with Asat, w fixed at the dng1 fit
        Asat, w = 3.655, 0.0214; Ar = A + RSP; return [dns(Ar / (1 + Ar / Asat), Q.s0), dns(w * Ar, Q.s0)]
    if kind == 'dngs3':  # dngs with a saturating low-SR group: x2 = w Ar / (1 + w Ar / Asat2)
        Asat, w, Asat2 = par; Ar = A + RSP; return [dns(Ar / (1 + Ar / Asat), Q.s0), dns(w * Ar / (1 + w * Ar / Asat2), Q.s0)]
    if kind == 'dngs3f':  # saturating low-SR group with Asat2 fixed (env ASAT2)
        Asat, w = par; A2 = float(os.environ['ASAT2']); Ar = A + RSP; return [dns(Ar / (1 + Ar / Asat), Q.s0), dns(w * Ar / (1 + w * Ar / A2), Q.s0)]
    if kind == 'lfix':  # loudness-fitted group DN: p 2.216, sigma 3.49, s0 0.19, Asat 1.28, w 0.0917 (r = RSP)
        Ar = A + RSP; return [dnsL(Ar / (1 + Ar / 1.28)), dnsL(0.0917 * Ar)]
    if kind == 'lfree':  # same DN, Asat and w free
        Asat, w = par; Ar = A + RSP; return [dnsL(Ar / (1 + Ar / Asat)), dnsL(w * Ar)]
    if kind == 'dnA2':  # DN on A first, then the two groups (saturation after DN)
        Asat, w = par; D = spec(A) / dz; return [D / (1 + D / Asat), w * D]
def info_grid(prof, kind, par):          # returns per level sum_k S^2 x (token mean), grid gradient
    P = arr_grid(prof); nL, nt = P.shape[1], P.shape[2]; out = np.zeros(nL)
    for t in range(nt):
        X = [np.stack([xfun(kind, np.maximum(P[:, i, t], 1e-12), par)[g] for i in range(nL)], 1) for g in range(len(xfun(kind, P[:, 0, t] + 1e-12, par)))]
        for x in X:
            S = np.gradient(np.log(np.maximum(x, 1e-300)), L1, axis=1); out += np.sum(S**2 * x, 0) / nt
    return out
def info_h(prof, kind, par):
    P = arr_h(prof); nL, nt = P.shape[1], P.shape[3]; out = np.zeros(nL)
    for t in range(nt):
        for i in range(nL):
            x0 = xfun(kind, np.maximum(P[:, i, 0, t], 1e-12), par); x1 = xfun(kind, np.maximum(P[:, i, 1, t], 1e-12), par)
            for a, b in zip(x0, x1):
                S = (np.log(b) - np.log(a)) / h; out[i] += np.sum(S**2 * a) / nt
    return out
def Teff(T, Tm): return T if Tm is None else T * Tm / (T + Tm)
cache = {}
def feats(kind, par):
    key = (kind, tuple(np.round(par, 6)) if par is not None else None)
    if key not in cache:
        cache[key] = dict(t=info_grid(R1.tone, kind, par), n=info_grid(R1.noise, kind, par),
                          f=[info_h(R4.fl[i], kind, par) for i in range(len(fd))],
                          v={'quiet': info_h(R4.vm_q, kind, par), 'LP': info_h(R4.vm_lp, kind, par), 'HP': info_h(R4.vm_hp, kind, par)})
    return cache[key]
def preds(kind, c, Tm, kF, kV, par):
    F = feats(kind, par); j = lambda I, T: 1/np.sqrt(c * Teff(T, Tm) * np.maximum(I, 1e-300))
    pH = np.r_[np.interp(Hl, L1, j(F['t'], .8)), np.interp(Hl, L1, j(F['n'], .5))]
    pF = kF * np.array([j(F['f'][i], fd[i]) for i in range(len(fd))]); pV = {k: kV * j(F['v'][k], .16) for k in VS}
    return pH, pF, pV
def score(pH, pF, pV):
    eH = np.log(pH) - np.log(np.r_[Ht, Hn]); eF = (np.log(pF) - np.log(Fd)).ravel(); eV = np.concatenate([np.log(pV[k]) - np.log(Vd[k]) for k in VS])
    return np.mean(eH**2) + np.mean(eF**2) + np.mean(eV**2)
def wf(j): return 10*np.log10(10**(j/10) - 1)
res = {}
for kind in sys.argv[2].split(','):
    for integ in ['mem']:
        npar = 3 if kind == 'dngs3' else (2 if kind in ('sat2', 'dng', 'dng1', 'dnA2', 'dngs', 'dngs3f', 'lfree') else 0)
        def err(lq):
            e = np.exp(lq); c, kF, kV = e[0], e[1], e[2]; i = 3
            Tm = e[i] if integ == 'mem' else None; i += integ == 'mem'
            par = tuple(e[i:i+npar]) if npar else None
            return score(*preds(kind, c, Tm, kF, kV, par))
        rng = np.random.default_rng(3); best = None
        n_start = 12 if npar else 6
        for _ in range(n_start):
            x0 = [np.log(10**rng.uniform(-2, 4)), 0, 0] + ([np.log(10**rng.uniform(-1.3, 0))] if integ == 'mem' else []) + ([np.log(10**rng.uniform(-1, 2)), np.log(10**rng.uniform(-3, 0))] if npar else []) + ([np.log(10**rng.uniform(-3, 0))] if npar == 3 else [])
            r = minimize(err, x0, method='Nelder-Mead', options=dict(xatol=1e-5, fatol=1e-9, maxiter=3000 if npar else 4000))
            if best is None or r.fun < best.fun: best = r
        e = np.exp(best.x); c, kF, kV = e[:3]; i = 3; Tm = e[i] if integ == 'mem' else None; i += integ == 'mem'; par = tuple(e[i:i+npar]) if npar else None
        pH, pF, pV = preds(kind, c, Tm, kF, kV, par)
        rH = np.sqrt(np.mean((pH - np.r_[Ht, Hn])**2)); rF = np.sqrt(np.mean((pF - Fd)**2)); rV = np.sqrt(np.mean(np.concatenate([pV[x] - Vd[x] for x in VS])**2))
        sF = [np.polyfit(np.log10(fd[fd <= 0.2]), np.log10(pF[fd <= 0.2, k]), 1)[0] for k in range(3)]
        sV = {x: 1 + np.polyfit(vL, wf(pV[x]), 1)[0] for x in VS}; dd = {x: wf(pV[x])[-1] - wf(pV['quiet'])[-1] for x in VS}
        tag = '%s/%s' % (kind, integ)
        res[tag] = dict(params=e.tolist(), rms=[rH, rF, rV], H=pH.tolist(), F=pF.tolist(), V={x: pV[x].tolist() for x in VS}, F_slope=sF, V_slope=sV, V_dBdiff85=dd)
        print('%-13s nfree %d | RMS H %.2f F %.2f V %.2f | tone %s | noise %s | Fl slope %s (data -0.20 -0.38 -0.31) | V slope q/LP/HP %.2f %.2f %.2f (0.89 0.93 1.01) | HP-LP penalty %.1f %.1f (6.6 2.2) | Tm %s par %s'
              % (tag, len(e), rH, rF, rV, ' '.join('%.2f' % v for v in pH[:6]), ' '.join('%.2f' % v for v in pH[6:]), ' '.join('%.2f' % v for v in sF), sV['quiet'], sV['LP'], sV['HP'], dd['HP'], dd['LP'], 'none' if Tm is None else '%.3f' % Tm, par))
        sys.stdout.flush()
json.dump(res, open(sys.argv[1], 'w'), indent=1)
