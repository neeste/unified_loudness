import os
WORK = os.environ.get('UL_WORK', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'work'))
"""Threshold in quiet and temporal integration at 1 kHz for fiber-group DN with spontaneous rate.
d'^2 = c T_eff sum_g sum_k (y1 - y0)^2 / ybar, y0 = response to silence (spont only). Usage: thr_spont.py json:tag:rsp ..."""
import sys, json, numpy as np, scipy.io as sio
R = sio.loadmat(os.path.join(WORK, '/id/id_thr.mat'.lstrip('/')), squeeze_me=True, struct_as_record=False)['R']
P1 = sio.loadmat(os.path.join(WORK, '/id/id_profiles.mat'.lstrip('/')), squeeze_me=True, struct_as_record=False); Q, dz = P1['Q'], float(P1['dz'])
W = np.exp(-0.5 * (Q.zdist / Q.sig) ** 2)
def dns(x, s0):
    x = np.maximum(x, 1e-12); E = dz * (W @ x); return x * ((x + s0) / (np.maximum(E, 1e-12) + s0)) ** (Q.p - 1)
iso = {125: 22.1, 250: 11.4, 500: 4.4, 1000: 2.4, 2000: -1.3, 3000: -5.8, 4000: -5.4, 6000: 4.3, 8000: 12.6}
A0 = np.zeros(60); out = {}
for arg in sys.argv[1:]:
    f, tag, rsp = arg.split(':'); rsp = float(rsp); e = json.load(open(f))[tag]['params']; c, Tm = e[0], e[3]; Asat, w = (e[4], e[5]) if len(e) > 4 else (3.655, 0.0214)
    dn = not tag.startswith('sat2')
    def groups(A):
        Ar = np.maximum(A, 0) + rsp; x = [Ar / (1 + Ar / Asat), w * Ar]
        return [dns(v, Q.s0) for v in x] if dn else x
    G0 = groups(A0)
    def thr(Ag, Lg, T):
        Te = T * Tm / (T + Tm); d = []
        for i in range(len(Lg)):
            s = sum(np.sum((y1 - y0) ** 2 / np.maximum((y1 + y0) / 2, 1e-300)) for y1, y0 in zip(groups(Ag[:, i]), G0)); d.append(np.sqrt(c * Te * s))
        d = np.array(d); i = np.argmax(d > 1); return np.interp(1.0, d[i-1:i+1], Lg[i-1:i+1]) if d.max() > 1 and i > 0 else np.nan
    tf = [thr(R.Af[i], np.atleast_1d(R.Lf).astype(float), 0.5) for i in range(len(R.f))]
    td = np.array([thr(R.Ad[i], np.atleast_1d(R.Ld).astype(float), R.dur[i]) for i in range(len(R.dur))]); i5 = list(R.dur).index(0.5)
    sl = np.polyfit(np.log10(R.dur[:5]), td[:5], 1)[0]
    print('%s rsp %g | thr %s | ISO %s | TI re 500 ms %s | slope 5-100 ms %.1f' % (tag, rsp, ' '.join('%.1f' % t for t in tf), ' '.join('%.1f' % iso[int(f)] for f in R.f), ' '.join('%.1f' % t for t in td - td[i5]), sl))
    out['%s/%g' % (tag, rsp)] = dict(f=list(map(float, R.f)), thr=tf, dur=list(map(float, R.dur)), ti=(td - td[i5]).tolist(), slope=sl)
json.dump(out, open(os.path.join(WORK, '/id/thr_spont_out.json'.lstrip('/')), 'w'), indent=1)
