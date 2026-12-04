#!/usr/bin/env python3
"""Fig. 8 (Draft 13: bottom y labels blank. Draft 12: moved into figures/ and written with plt_common.py, so dashes, line weights and lettering match
the other figures). Model without fiber-group normalization. Per-CF window-mean rates of the high-SR group
x1 = u/(1 + u/u_sat) and low-SR group x2 = beta u, and the intensity information per CF, (d ln x/dL)^2 x, as a
fraction of the total over CF and both groups at that level. 1-kHz tone (top row) and 100-8000 Hz noise (bottom row),
40 dB SPL solid, 80 dB SPL dashed. Information panels: high-SR line only, low-SR line with open circles.
Data: data/mech.json (adaptation-test/draft8/mech.m; u_sat 1.0083, beta 0.005, r 0.1). Writes fig8_mechanism.plt."""
import json, os, numpy as np
from plt_common import write, grid
H = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(H, 'data', 'mech.json'))); cf = np.array(D['cf']); lx = list(np.log10(cf))
W, Hh = 1.9, 1.6; G = grid(3, 2, w=W, h=Hh, gx=0.75, gy=0.6)
xa = [(2, '0.1'), (3, '1'), (4, '10')]
LT = (0, 2)                                    # 40 dB solid, 80 dB dashed
sym_idx = np.arange(2, 60, 6)                  # sparse circles on the low-SR information curves
def lg(v): return list(np.log10(np.maximum(np.asarray(v, float), 1e-12)))
fr, k = [], 0
for row, nm in ((0, 'tone'), (1, 'noise')):
    M = {g: np.array(v) for g, v in D[nm].items()}
    for gx, ylo, yhi in (('X1', -1.5, 0.5), ('X2', -3.5, 0.5)):
        x0, y0 = G[k]; k += 1
        ser = [dict(kind='line', lintype=LT[il], x=lx, y=lg(M[gx][:, il])) for il in (0, 1)]
        fr.append(dict(x0=x0, y0=y0, w=W, h=Hh, xmin=2, xmax=4, ymin=ylo, ymax=yhi, title=f'({chr(96 + k)})',
                       xannot=xa, xlabel='CF (kHz)' if row == 1 else '', xnum=True,
                       yannot=[(v, None if abs(v - ylo) < 1e-9 else f'{v:g}') for v in np.arange(ylo, yhi + 1e-9, 0.5 if yhi - ylo <= 2 else 1.0)],   # bottom label blank: it met the 0.1-kHz label
                       ylabel='log10 rate', series=ser))
    I1, I2 = M['IX1'], M['IX2']; tot = (I1 + I2).sum(0); ser = []
    for il in (0, 1):
        ser += [dict(kind='line', lintype=LT[il], x=lx, y=lg(I1[:, il] / tot[il])),
                dict(kind='line', lintype=LT[il], x=lx, y=lg(I2[:, il] / tot[il])),
                dict(kind='sym', symbol=1, x=[lx[i] for i in sym_idx], y=lg(I2[sym_idx, il] / tot[il]))]
    x0, y0 = G[k]; k += 1
    fr.append(dict(x0=x0, y0=y0, w=W, h=Hh, xmin=2, xmax=4, ymin=-6, ymax=0, title=f'({chr(96 + k)})',
                   xannot=xa, xlabel='CF (kHz)' if row == 1 else '', xnum=True,
                   yannot=[(v, None if v == -6 else f'{v:g}') for v in range(-6, 1)], ylabel='log10 fraction', series=ser))
write(os.path.join(H, 'fig8_mechanism.plt'), fr)
