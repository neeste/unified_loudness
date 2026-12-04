"""Sec. V F 1: ID information in quiet vs HP noise (1900-10000 Hz, -25 dB/Hz) for a 950-Hz and 1-kHz tone,
model without fiber-group normalization (per-sample x1, x2 = w(P + r); Asat 1.0083, w 0.005, r 0.1)."""
import json, sys, numpy as np, scipy.io as sio
cf = np.array(json.load(open('/mnt/project-files/adaptation-test/draft7/mech.json'))['cf'])
asat, w, r = 1.0083, 0.005, 0.1; out = {}
for tag, fn in (('950', '/tmp/work/id/nodn_v.mat'), ('1000', '/tmp/work/id/nodn_k.mat')):
    try: R = sio.loadmat(fn, squeeze_me=True, struct_as_record=False)['R']
    except FileNotFoundError: continue
    AS, RR = list(np.atleast_1d(R.AS)), list(np.atleast_1d(R.RR)); h = float(R.h); L = np.atleast_1d(R.vm_L)
    def info(O):
        P = np.asarray(O.P, float); X = np.asarray(O.X, float)
        if P.ndim == 3: P = P[..., None]; X = X[:, :, :, None]
        ys = (X[..., AS.index(asat), RR.index(r)], w * (P + r)); I = []
        for y in ys:
            S = (np.log(y[:, :, 1, :]) - np.log(y[:, :, 0, :])) / h; I.append(np.mean(S**2 * y[:, :, 0, :], -1))  # CF x level
        return I
    q, n = info(R.vm_q), info(R.vm_hp); hi = cf > 1900; res = []
    for il, lev in enumerate(L):
        if lev < 60: continue
        tq = q[0][:, il] + q[1][:, il]; tn = n[0][:, il] + n[1][:, il]
        d = dict(L=float(lev), frac_above_1900_quiet=float(tq[hi].sum() / tq.sum()), frac_above_1900_HP=float(tn[hi].sum() / tn.sum()),
                 total_HP_re_quiet=float(tn.sum() / tq.sum()), low_cf_kept=float(tn[~hi].sum() / tq[~hi].sum()),
                 lowSR_share_quiet=float(q[1][:, il].sum() / tq.sum()), lowSR_share_HP=float(n[1][:, il].sum() / tn.sum()))
        res.append(d)
        print(tag, '%2d dB | >1.9k quiet %.2f HP %.2f | total HP/quiet %.3f (%.1f dB in JND) | <=1.9k kept %.2f | lowSR quiet %.2f HP %.2f'
              % (lev, d['frac_above_1900_quiet'], d['frac_above_1900_HP'], d['total_HP_re_quiet'], 5*np.log10(1/d['total_HP_re_quiet']),
                 d['low_cf_kept'], d['lowSR_share_quiet'], d['lowSR_share_HP']))
    out[tag] = res
json.dump(out, open('/mnt/project-files/adaptation-test/draft8/hp_info.json', 'w'), indent=1)
