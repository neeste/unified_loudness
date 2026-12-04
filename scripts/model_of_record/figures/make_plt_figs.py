#!/usr/bin/env python3
"""Write fig2..fig7 pltfiles for the model of record (Draft 13, 2026-12-04). Loudness (Figs. 2 to 4) is unchanged
from the frozen model of 2026-12-03; Fig. 5 uses the refit without fiber-group normalization (data/id_record.json =
adaptation-test/draft8/results/single_group.json, 'both'); Figs. 6 and 7 use the model-of-record AM fit
(data/am_record.json = draft7/results/fitNODN_c4_v1.json); Fig. 7 adds the Dau et al. (1997b) predictions
(data/dau97b.json). Line types: 0 solid, 2 dashed, 4 dash-dot, all drawn as solid pieces (plt_common.py).
Symbols: 1 circle, 2 up-triangle, 3 down-triangle. write() runs the layout check after each file.
Render each:
  plt -m8 figN.plt | python3 tools/crop_svg.py /dev/stdin figN.svg && python3 tools/svg_to_pdf.py figN.svg figN pt=11"""
import json, os, math
import numpy as np
from plt_common import write, grid, logax
H = os.path.dirname(os.path.abspath(__file__)); D = lambda f: json.load(open(os.path.join(H, 'data', f)))
nan = lambda a: np.array([[np.nan if v is None else v for v in r] for r in a], float) if isinstance(a[0], list) else np.array([np.nan if v is None else v for v in a], float)
L8 = [30, 40, 50, 60, 70, 80, 90, 100]
dn, nea = D('dn_inst.json'), D('nea.json')
P_dn, P_nea = dn['runs'][0]['pred'], nea['runs'][0]['pred']
def fmean(a): return list(np.nanmean(nan(a), 0))
tk = lambda vals: [(v, f'{v:g}') for v in vals]
# ---------- Fig. 2: CLS, level difference re equally loud 1-kHz tone, mean over 8 frequencies
keys = [('BT_qoct', '(a) 1/4-oct noise'), ('BT_1oct', '(b) 1-oct noise'), ('UW_qoct', '(c) 1/4-oct SAM'),
        ('UW_1oct', '(d) 1-oct SAM'), ('UW_20Hz', '(e) 20-Hz SAM'), ('UW_100Hz', '(f) 100-Hz SAM')]
fr = []
for i, ((k, t), (x0, y0)) in enumerate(zip(keys, grid(3, 2, h=1.75))):
    fr.append(dict(x0=x0, y0=y0, w=2.0, h=1.75, xmin=20, xmax=110, ymin=-8, ymax=4, title=t,
                   xannot=tk((30, 50, 70, 90)), yannot=tk((-8, -4, 0, 4)),
                   xnum=i >= 3, ynum=i % 3 == 0, xlabel='level (dB SPL)' if i >= 3 else '', ylabel='level diff. (dB)' if i % 3 == 0 else '',
                   series=[dict(kind='sym', symbol=1, x=L8, y=fmean(dn['targets'][k])),
                           dict(kind='line', lintype=0, x=L8, y=fmean(P_dn[k])),
                           dict(kind='line', lintype=2, x=L8, y=fmean(P_nea[k]))]))
write(os.path.join(H, 'fig2_cls.plt'), fr)
# ---------- Fig. 3: (a) Leibold bandwidth effect, (b) 1/4-oct noise, model minus data by level
bw = [46, 92, 231, 465, 956, 2119]; lx = [math.log10(b) for b in bw]
q_dn = np.nanmean(nan(P_dn['BT_qoct']) - nan(dn['targets']['BT_qoct']), 0); q_nea = np.nanmean(nan(P_nea['BT_qoct']) - nan(dn['targets']['BT_qoct']), 0)
fr = [dict(x0=1.0, y0=1.0, w=2.4, h=1.8, xmin=math.log10(30), xmax=math.log10(3000), ymin=-8, ymax=10, title='(a) Leibold et al.',
           xannot=logax([50, 100, 200, 500, 1000, 2000], show=(50, 200, 500, 2000)), yannot=tk((-8, -4, 0, 4, 8)),
           xlabel='bandwidth (Hz)', ylabel='level diff. (dB)',
           series=[dict(kind='sym', symbol=1, x=lx, y=dn['leib_data']), dict(kind='line', lintype=0, x=lx, y=dn['runs'][0]['leib']),
                   dict(kind='line', lintype=2, x=lx, y=nea['runs'][0]['leib'])]),
      dict(x0=4.35, y0=1.0, w=2.4, h=1.8, xmin=20, xmax=110, ymin=-4, ymax=6, title='(b) 1/4-oct noise',
           xannot=tk((30, 50, 70, 90)), yannot=tk((-4, -2, 0, 2, 4, 6)),
           xlabel='level (dB SPL)', ylabel='model-data (dB)',
           series=[dict(kind='line', lintype=0, pt=0.55, x=[20, 110], y=[0, 0]), dict(kind='line', lintype=0, x=L8, y=list(q_dn)),
                   dict(kind='line', lintype=2, x=L8, y=list(q_nea))])]
write(os.path.join(H, 'fig3_mbld.plt'), fr)
# ---------- Fig. 4: loudness and duration
du = D('fig4_duration.json')
fr = [dict(x0=1.0, y0=1.0, w=2.4, h=1.8, xmin=0, xmax=100, ymin=0, ymax=30, title='(a) 5 vs 200 ms',
           xannot=tk((0, 20, 40, 60, 80, 100)), yannot=tk((0, 10, 20, 30)),
           xlabel='200-ms tone (dB SPL)', ylabel='level diff. (dB)',
           series=[dict(kind='sym', symbol=1, x=du['buus_L'], y=du['buus_data']), dict(kind='line', lintype=0, x=du['buus_L'], y=du['buus_model'])]),
      dict(x0=3.9, y0=1.0, w=2.4, h=1.8, xmin=0, xmax=100, ymin=0, ymax=30, title='(b) 1 kHz', ynum=False,
           xannot=tk((0, 20, 40, 60, 80, 100)), yannot=tk((0, 10, 20, 30)),
           xlabel='shorter tone (dB SPL)',
           series=[dict(kind='sym', symbol=1, x=du['flor_L530'], y=du['flor_d530']), dict(kind='line', lintype=0, x=du['flor_L530'], y=du['flor_m530']),
                   dict(kind='sym', symbol=2, x=du['flor_L30200'], y=du['flor_d30200']), dict(kind='line', lintype=2, x=du['flor_L30200'], y=du['flor_m30200'])])]
write(os.path.join(H, 'fig4_duration.plt'), fr)
# ---------- Fig. 5: intensity discrimination (model of record: two unnormalized fiber groups, r 0.1, per sample)
idr = dict(D('id_record.json')['both']); _h = D('id_frozen.json')['ps']
for _k in ('Hl', 'Ht', 'Hn'): idr[_k] = _h[_k]          # Houtsma levels and data (no per-study scale)
Hl = idr['Hl']; Hm = idr['H']
fd = [math.log10(1000 * v) for v in idr['fd']]; F = np.array(idr['F']); Fd = np.array(idr['Fdata'])   # duration in ms
vL = idr['vL']; xy = tk((20, 40, 60, 80)); LT3 = (0, 2, 4)
XR = 4.35
fr = [dict(x0=1.0, y0=3.15, w=2.4, h=1.8, xmin=10, xmax=80, ymin=0, ymax=2, title='(a) 1-kHz tone', xannot=xy, yannot=tk((0, 0.5, 1, 1.5, 2)),
           xlabel='level (dB SPL)', ylabel='JND (dB)', series=[dict(kind='sym', symbol=1, x=Hl, y=idr['Ht']), dict(kind='line', lintype=0, x=Hl, y=Hm[:6])]),
      dict(x0=XR, y0=3.15, w=2.4, h=1.8, xmin=10, xmax=80, ymin=0, ymax=2, title='(b) broadband noise', xannot=xy, yannot=tk((0, 0.5, 1, 1.5, 2)),
           xlabel='level (dB SPL)', ylabel='JND (dB)', series=[dict(kind='sym', symbol=1, x=Hl, y=idr['Hn']), dict(kind='line', lintype=0, x=Hl, y=Hm[6:])]),
      dict(x0=1.0, y0=0.6, w=2.4, h=1.8, xmin=math.log10(1.5), xmax=math.log10(3000), ymin=0, ymax=6, title='(c) 1 kHz, duration',
           xannot=logax([2, 10, 100, 1000]), yannot=tk((0, 2, 4, 6)), xlabel='duration (ms)', ylabel='JND (dB)',
           series=sum([[dict(kind='sym', symbol=k + 1, x=fd, y=list(Fd[:, k])), dict(kind='line', lintype=LT3[k], x=fd, y=list(F[:, k]))] for k in range(3)], [])),
      dict(x0=XR, y0=0.6, w=2.4, h=1.8, xmin=25, xmax=90, ymin=0, ymax=2.5, title='(d) 950 Hz, masking', xannot=tk((30, 45, 60, 75, 90)),
           yannot=tk((0, 0.5, 1, 1.5, 2)) + [(2.5, None)], xlabel='tone level (dB SPL)', ylabel='JND (dB)',
           series=sum([[dict(kind='sym', symbol=k + 1, x=vL, y=idr['Vdata'][c]), dict(kind='line', lintype=LT3[k], x=vL, y=idr['V'][c])] for k, c in enumerate(('quiet', 'LP', 'HP'))], []))]
write(os.path.join(H, 'fig5_id.plt'), fr)
# ---------- Figs. 6 and 7: AM detection (model of record)
am, ad = D('am_record.json'), D('am_data.json'); tr = am['train']; dau = D('dau97b.json')
fmx = lambda v: math.log10(v)
XL, YL = 'mod. freq. (Hz)', '20 log m (dB)'
def amf(x0, y0, xs, ticks, title, ser, ynum=True, xlabel=XL, ylabel=YL, ymin=-35, ymax=0, w=2.0, pos='bl', ystep=None, show=None):
    st = ystep or (5 if ymax - ymin <= 25 else 10)
    return dict(x0=x0, y0=y0, w=w, h=1.6, xmin=xs[0], xmax=xs[1], ymin=ymin, ymax=ymax, title=title, xannot=logax(ticks, show),
                yannot=tk(range(ymin, ymax + 1, st)), ynum=ynum, xlabel=xlabel, ylabel=ylabel if ynum else '', series=ser, title_pos=pos)
# Fig. 6: (a) to (c) top row, (d) and (e) bottom row; (e) has its own y axis, so a wider gap before it
W6, GX, GY = 2.0, 0.35, 0.55; yt, yb = 1.0 + 1.6 + GY, 1.0
X6 = [1.0, 1.0 + W6 + GX, 1.0 + 2 * (W6 + GX)]
fr = []
fm = [fmx(v) for v in ad['vm_fm']]
fr.append(amf(X6[0], yt, (math.log10(3), math.log10(1500)), [4, 16, 64, 250, 1000], '(a) broadband',
              [dict(kind='sym', symbol=1, x=fm, y=ad['vm_thr']), dict(kind='line', lintype=0, x=fm, y=tr['step3'])], show=(4, 16, 64, 250)))
nb = [fmx(v) for v in ad['nb_fm']]; t4 = np.array(tr['step4'])
pos_nb = [(X6[1], yt), (X6[2], yt), (X6[0], yb)]
for k, bw in enumerate(ad['nb_bw']):
    fr.append(amf(*pos_nb[k], (math.log10(2), math.log10(150)), [3, 10, 30, 100], f'({"bcd"[k]}) {bw}-Hz band',
                  [dict(kind='sym', symbol=1, x=nb, y=ad['nb_thr'][k]), dict(kind='line', lintype=0, x=nb, y=list(t4[k]))], ynum=k == 2))
f9 = [fmx(v) for v in ad['f9_fm']]
fr.append(amf(X6[1] + 0.6, yb, (math.log10(15), math.log10(150)), [20, 50, 100], '(e) masking',
              [dict(kind='sym', symbol=1, x=f9, y=ad['f9_mean']), dict(kind='line', lintype=0, x=f9, y=tr['masking'])],
              ylabel='masking (dB)', ymin=0, ymax=25, pos='tl', w=2.0))
write(os.path.join(H, 'fig6_am_train.plt'), fr)
# Fig. 7
G = grid(3, 1, w=2.1, gx=0.35); fr = []
for k, (part, title, rng, ticks, pos) in enumerate([('sr', '(a) broadband', (math.log10(6), math.log10(700)), [8, 32, 128, 512], 'bl'),
                                                    ('d400', '(b) 400 ms', (math.log10(2), math.log10(800)), [2.5, 10, 40, 160, 640], 'bl'),
                                                    ('d50', '(c) 50 ms', (math.log10(15), math.log10(800)), [20, 80, 320], 'bl')]):
    x = [fmx(v) for v in am[part]['fm']]
    ser = [dict(kind='sym', symbol=1, x=x, y=am[part]['data']), dict(kind='line', lintype=0, x=x, y=am[part]['thr'])]
    if part in ('d400', 'd50'):          # Dau et al. (1997b) model, read from their Fig. 10
        n = part[1:]; assert list(dau['fm' + n]) == list(am[part]['fm'])
        ser.append(dict(kind='line', lintype=2, x=x, y=dau['dau' + n]))
    fr.append(amf(*G[k], rng, ticks, title, ser, ynum=k == 0, w=2.1, pos=pos))
write(os.path.join(H, 'fig7_am_heldout.plt'), fr)
