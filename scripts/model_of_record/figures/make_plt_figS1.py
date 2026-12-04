#!/usr/bin/env python3
"""Supplement Fig. S1 (Draft 11 layout): CLS per frequency, as figS1_cls_freq.plt. Rows: the six CLS stimulus
types (row headings at the right, outside the frames); columns: 0.25 to 4 kHz (column headings above the top row,
'kHz' once). Level difference re an equally loud 1-kHz tone versus level. Circles, data; solid, DN at each sample
(Eq. 3); dashed, NEA (Eq. 2). Same data as Fig. 2 (data/dn_inst.json, data/nea.json; axis 0 of each 8 x 8 array is
frequency, axis 1 is level). Edit this generator, not the pltfile."""
import json, os
from plt_common import write, CAP
H = os.path.dirname(os.path.abspath(__file__)); D = lambda f: json.load(open(os.path.join(H, 'data', f)))
dn, nea = D('dn_inst.json'), D('nea.json'); Pd, Pn = dn['runs'][0]['pred'], nea['runs'][0]['pred']
L8 = [30, 40, 50, 60, 70, 80, 90, 100]
FREQ = ['0.25', '0.5', '0.75', '1', '1.5', '2', '3', '4 kHz']
ROWS = [('BT_qoct', ('1/4-oct', 'noise')), ('BT_1oct', ('1-oct', 'noise')), ('UW_qoct', ('1/4-oct', 'SAM')),
        ('UW_1oct', ('1-oct', 'SAM')), ('UW_20Hz', ('20-Hz', 'SAM')), ('UW_100Hz', ('100-Hz', 'SAM'))]
W, Hh, GX, GY, X0, Y0 = 0.75, 0.75, 0.08, 0.30, 0.9, 0.9
NR, NC = len(ROWS), len(FREQ)
v = lambda a: [None if (x is None or x != x) else x for x in a]
fr = []
for r, (k, name) in enumerate(ROWS):
    for c in range(NC):
        left, bottom = c == 0, r == NR - 1
        fr.append(dict(x0=X0 + c * (W + GX), y0=Y0 + (NR - 1 - r) * (Hh + GY), w=W, h=Hh,
                       xmin=20, xmax=110, ymin=-8, ymax=8,
                       xannot=[(x, str(x)) for x in (40, 80)], yannot=[(y, str(y)) for y in (-8, 0, 8)] + [(-4, None), (4, None)],
                       xnum=bottom, ynum=left, ylabel='level difference (dB)' if (left and r == 2) else '', ylabel_span=True,
                       series=[dict(kind='sym', symbol=1, x=L8, y=v(dn['targets'][k][c])),
                               dict(kind='line', lintype=0, x=L8, y=v(Pd[k][c])),
                               dict(kind='line', lintype=2, x=L8, y=v(Pn[k][c]))]))
xr = X0 + NC * W + (NC - 1) * GX; ytop = Y0 + NR * Hh + (NR - 1) * GY
texts = [(X0 + c * (W + GX) + W / 2, ytop + 0.15, f, 'cen') for c, f in enumerate(FREQ)]
for r, (k, (a, b)) in enumerate(ROWS):
    yc = Y0 + (NR - 1 - r) * (Hh + GY) + Hh / 2
    texts += [(xr + 0.10, yc + 0.9 * CAP, a, 'lef'), (xr + 0.10, yc - 0.9 * CAP, b, 'lef')]
texts.append(((X0 + xr) / 2, Y0 - 0.08 - CAP - 0.12 - CAP / 2 - 0.02, 'level (dB SPL)', 'cen'))
write(os.path.join(H, 'figS1_cls_freq.plt'), fr, texts)
