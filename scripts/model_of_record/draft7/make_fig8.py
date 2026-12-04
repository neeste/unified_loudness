#!/usr/bin/env python3
"""Fig. 8 (Draft 7): model without the fiber-group DN (Eq. 6). Per-CF window-mean rates of the high-SR group
x1 = A/(1+A/Asat) and low-SR group x2 = w A, and the ID information per CF, (d ln x/dL)^2 x, as a fraction of
the total over CF and both groups at that level. 1-kHz tone (top row) and 100-8000 Hz noise (bottom row),
40 dB SPL solid, 80 dB SPL dashed. Info panels: high-SR line only, low-SR line with open circles.
Data: mech.json (mech.m, groups Asat 1.0083, w 0.005, r 0.1). Writes fig8_mechanism.plt and fig8_preview.png."""
import json, math, sys, numpy as np
sys.path.insert(0, '/mnt/project-files/figures'); from plt_common import write, grid
D = json.load(open('mech.json')); cf = np.array(D['cf']); lx = np.log10(cf)
W, H = 1.9, 1.6; G = grid(3, 2, w=W, h=H, gx=0.75, gy=0.6)
xa = [(2, '0.1'), (3, '1'), (4, '10')]
LT = (0, 2)                                    # 40 dB solid, 80 dB dashed
sym_idx = np.arange(2, 60, 6)                  # sparse circles on the low-SR information curves
def lg(v): return np.log10(np.maximum(np.asarray(v, float), 1e-12))
fr, k = [], 0
for row, nm in ((0, 'tone'), (1, 'noise')):
    M = {g: np.array(v) for g, v in D[nm].items()}
    for gx, ylo, yhi, yl in (('X1', -1.5, 0.5, 'log10 high-SR rate'), ('X2', -3.5, 0.5, 'log10 low-SR rate')):
        ser = [dict(kind='line', lintype=LT[il], x=lx, y=lg(M[gx][:, il])) for il in (0, 1)]
        x0, y0 = G[k]; k += 1
        fr.append(dict(x0=x0, y0=y0, w=W, h=H, xmin=2, xmax=4, ymin=ylo, ymax=yhi, title=f'({chr(96+k)})',
                       xannot=xa, xlabel='CF (kHz)' if row == 1 else '', xnum=True,
                       yannot=[(v, f'{v:g}') for v in np.arange(ylo, yhi + 1e-9, 0.5 if yhi - ylo <= 2 else 1.0)],
                       ylabel=yl, series=ser))
    I1, I2 = M['IX1'], M['IX2']; tot = (I1 + I2).sum(0); ser = []
    for il in (0, 1):
        ser.append(dict(kind='line', lintype=LT[il], x=lx, y=lg(I1[:, il] / tot[il])))
        ser.append(dict(kind='line', lintype=LT[il], x=lx, y=lg(I2[:, il] / tot[il])))
        ser.append(dict(kind='sym', symbol=1, x=lx[sym_idx], y=lg(I2[sym_idx, il] / tot[il])))
    x0, y0 = G[k]; k += 1
    fr.append(dict(x0=x0, y0=y0, w=W, h=H, xmin=2, xmax=4, ymin=-6, ymax=0, title=f'({chr(96+k)})',
                   xannot=xa, xlabel='CF (kHz)' if row == 1 else '', xnum=True,
                   yannot=[(v, f'{v:g}') for v in range(-6, 1)], ylabel='log10 information fraction', series=ser))
write('fig8_mechanism.plt', fr)
# preview (matplotlib, black and white, same layout)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig = plt.figure(figsize=(1 + 3*W + 2*0.75 + 0.3, 1 + 2*H + 0.6 + 0.4))
FW, FH = fig.get_size_inches()
for F in fr:
    ax = fig.add_axes([(F['x0'] - 0.3) / FW, (F['y0'] - 0.5) / FH, F['w'] / FW, F['h'] / FH])
    for S in F['series']:
        x, y = np.asarray(S['x']), np.asarray(S['y']); m = (y >= F['ymin']) & (y <= F['ymax'])
        if S['kind'] == 'line': ax.plot(x, np.clip(y, F['ymin'] - 1, F['ymax'] + 1), 'k', ls={0: '-', 2: '--', 1: ':'}[S['lintype']], lw=1.2)
        else: ax.plot(x[m], y[m], 'ko', mfc='w', ms=4)
    ax.set_xlim(F['xmin'], F['xmax']); ax.set_ylim(F['ymin'], F['ymax'])
    ax.set_xticks([v for v, _ in F['xannot']]); ax.set_xticklabels([l for _, l in F['xannot']])
    ax.set_yticks([v for v, _ in F['yannot']]); ax.set_yticklabels([l for _, l in F['yannot']])
    ax.tick_params(direction='in', labelsize=8); ax.set_xlabel(F['xlabel'], fontsize=8); ax.set_ylabel(F['ylabel'], fontsize=8)
    ax.text(0.04, 0.96, F['title'], transform=ax.transAxes, va='top', fontsize=8)
fig.savefig('fig8_preview.png', dpi=150)
