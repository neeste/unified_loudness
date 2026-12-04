"""r refit to ISO 226 (2.4 dB SPL at 1 kHz, 500 ms) for per-sample and window-mean read-outs, Asat 1.0083, w 0.005."""
import os, sys, json, numpy as np
os.environ['NODN_SFX'] = '_rlow'; sys.path.insert(0, '/tmp/repro/scripts/id'); import fit_nodn as F, thr_nodn as T
out = []
for mode in ('ps', 'wm'):
    for r in F.RR:
        d = F.fit(1.0083, r, mode, 0.005); d['par'] = (1.0083, 0.005, r, mode); d.update(T.thresholds(d)); del d['par']; out.append(d)
        print('%s r %.2f obj %.4f RMS %s c %.1f Tm %.4f cTm %.1f kF %.3f kV %.3f HP %.1f LP %.1f slopes %s | thr1k %.2f | thr %s | TI slope %.1f'
              % (mode, r, d['obj'], ' '.join('%.2f' % v for v in d['rms']), d['c'], d['Tm'], d['cTm'], d['kF'], d['kV'], d['pen']['HP'], d['pen']['LP'],
                 ' '.join('%.2f' % v for v in d['F_slope']), d['thr'][3], ' '.join('%.1f' % v for v in d['thr']), d['slope_5_100ms']), flush=True)
json.dump(out, open('/mnt/project-files/adaptation-test/draft8/r_iso226.json', 'w'), indent=1)
