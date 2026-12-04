"""Thresholds in quiet and temporal integration at 1 kHz without Eq. 6, and the spontaneous-rate scan.
For each r: refit the ID model (fit_nodn.fit, Asat and w fixed), then thresholds with that c, T_m.
Reads work/id/nodn_{h,f,v,t}.mat. Writes work/id/thr_nodn.json."""
import os, sys, json, numpy as np, scipy.io as sio
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fit_nodn as F
WORK = F.WORK; RT = sio.loadmat(os.path.join(WORK, 'id', 'nodn_t%s.mat' % F.SFX), squeeze_me=True, struct_as_record=False)['R']
AS, RR = F.AS, F.RR; Lf = np.atleast_1d(RT.Lf).astype(float)
ISO = {125: 28.0, 250: 17.5, 500: 9.5, 1000: 5.5, 2000: 11.5, 3000: 13.0, 4000: 15.0, 6000: 16.0, 8000: 15.5}
def ys(O, asat, w, r, mode):
    P = np.asarray(O.P, float); X = np.asarray(O.X, float)
    if P.ndim == 1: P = P[:, None]
    X = X.reshape(P.shape + (len(AS), len(RR)))
    A = P + r; x1 = X[:, :, AS.index(asat), RR.index(r)] if mode == 'ps' else A / (1 + A / asat)
    return x1, w * A
def thr(O, T, d):
    y = ys(O, *d['par']); z = ys(RT.t0, *d['par']); Te = T * d['Tm'] / (T + d['Tm'])
    dp = np.sqrt(d['c'] * Te * sum(np.sum((Y - Z) ** 2 / ((Y + Z) / 2), 0) for Y, Z in zip(y, z)))
    i = int(np.argmax(dp > 1)); return float(np.interp(1, dp[i-1:i+1], Lf[i-1:i+1]))
def thresholds(d):
    tf = [thr(RT.tf[i], .5, d) for i in range(len(RT.f))]
    td = np.array([thr(RT.td[i], RT.dur[i], d) for i in range(len(RT.dur))]); td0 = td - td[list(RT.dur).index(0.5)]
    return dict(f=list(map(float, RT.f)), thr=tf, iso=[ISO[int(f)] for f in RT.f], dur=list(map(float, RT.dur)), thr_dur=td.tolist(),
                ti=td0.tolist(), slope_5_100ms=float(np.polyfit(np.log10(RT.dur[:5]), td0[:5], 1)[0]))
if __name__ == '__main__':
    out = []
    for asat, w in ((1.0083, 0.005), (1.0083, 0.0025), (2, 0.005)):
        for r in RR:
            for mode in ('ps', 'wm'):
                d = F.fit(asat, r, mode, w); d['par'] = (asat, w, r, mode); d.update(thresholds(d)); del d['par']; out.append(d)
                print('Asat %g w %g r %.2f %s obj %.4f RMS %s cTm %.1f Tm %.3f HP %.1f LP %.1f | thr1k %.1f | ti slope %.1f | thr %s'
                      % (asat, w, r, mode, d['obj'], ' '.join('%.2f' % v for v in d['rms']), d['cTm'], d['Tm'], d['pen']['HP'], d['pen']['LP'],
                         d['thr'][3], d['slope_5_100ms'], ' '.join('%.1f' % v for v in d['thr'])), flush=True)
    json.dump(out, open(os.path.join(WORK, 'id', 'thr_nodn.json'), 'w'), indent=1)
