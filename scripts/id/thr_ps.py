"""Thresholds in quiet and temporal integration at 1 kHz for the frozen model (per-sample fiber-group DN).
Reads work/id/thr_ps.mat (thr_ps.m); writes work/id/thr_ps.json. Parameters c, Tm from the frozen fit."""
import os, json, numpy as np, scipy.io as sio
WORK = os.environ.get('UL_WORK', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'work'))
R = sio.loadmat(os.path.join(WORK, 'id', 'thr_ps.mat'), squeeze_me=True, struct_as_record=False)['R']
c, Tm = 1947.7, 0.074
y0 = [np.atleast_1d(R.Y01).ravel(), np.atleast_1d(R.Y02).ravel()]
def thr(Y1, Y2, Lg, T):
    Te = T * Tm / (T + Tm); d = np.array([np.sqrt(c * Te * sum(np.sum((Y[:, i] - z) ** 2 / ((Y[:, i] + z) / 2)) for Y, z in zip((Y1, Y2), y0))) for i in range(len(Lg))])
    i = np.argmax(d > 1); return float(np.interp(1, d[i-1:i+1], Lg[i-1:i+1]))
Lf = np.atleast_1d(R.Lf).astype(float)
tf = [thr(R.Yf1[i], R.Yf2[i], Lf, .5) for i in range(len(R.f))]
td = np.array([thr(R.Yd1[i], R.Yd2[i], Lf, R.dur[i]) for i in range(len(R.dur))]); td -= td[list(R.dur).index(0.5)]
out = dict(f=list(map(float, R.f)), thr=tf, dur=list(map(float, R.dur)), ti=td.tolist(), slope_5_100ms=float(np.polyfit(np.log10(R.dur[:5]), td[:5], 1)[0]))
json.dump(out, open(os.path.join(WORK, 'id', 'thr_ps.json'), 'w'), indent=1); print(out)
