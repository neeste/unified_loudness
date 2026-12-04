#!/usr/bin/env python3
"""Fig. 1 model diagram (model of record, Draft 13) as fig1_model.plt, after RC_src/plt/plots/blockdiagram.plt:
no axes, data coordinates in inches, plain boxes and arrows, one lettering size, no fills.
Draft 11: the shared box is the neural-excitation pattern (rate per CF, before low-pass filtering); a 5-ms lowpass
gives the loudness channel, which feeds loudness and the fiber groups; the AM branch has its own 300-Hz lowpass.
Lines in a box are at most 11 characters, so the plot is about 7.9 in wide (under 7 in when rendered at 11 pt).
Edit this generator, not the pltfile."""
import os
H = os.path.dirname(os.path.abspath(__file__))
CAP, CW = 0.12, 0.10
from plt_common import PT_PER, LINE_PT

LS = 1.7 * CAP                      # line pitch inside a box
W, G = 1.3, 0.3                     # box width, gap (arrow length)
X1, BUS = 0.35, 0.12                # first column, bus x
col = lambda k: X1 + (k - 1) * (W + G)
XMAX, YMAX = col(5) + W + 0.1, 7.2
LWT = round(LINE_PT / (PT_PER * (XMAX + YMAX) / 2), 3)   # same printed weight as the plots (mean frame side)
out = ['; fig1_model.plt  written by make_plt_fig1.py', 'head=0',
       'xaxis=0 : yaxis=0 : taxis=0 : raxis=0',
       f'xllc=0.1 : yllc=0.3 : xlen={XMAX:.2f} : ylen={YMAX} : xmin=0 : xmax={XMAX:.2f} : ymin=0 : ymax={YMAX}',
       f'pltcol=0 : pltlwt={LWT} : arosiz=0.7']
boxes, texts, arrows, lines = [], [], [], []
def box(x, yc, w, lab):
    assert max(len(s) for s in lab) * CW <= w - 0.18, lab      # at least 0.09 in clear on each side
    h = len(lab) * LS + 0.25
    boxes.append((x, yc - h / 2, x + w, yc + h / 2))
    y = yc + (len(lab) - 1) * LS / 2
    for s in lab:
        texts.append((x + w / 2, y, s)); y -= LS
    return (x, yc - h / 2, x + w, yc + h / 2)
YT = 6.3
A = box(col(1), YT, W, ['stimulus'])
B = box(col(2), YT, W, ['gammatone', 'filterbank,', 'compression', '(Eq. 1),', '60 CFs'])
C = box(col(3), YT, W, ['neural-', 'excitation', 'pattern:', 'rate per CF'])
arrows += [((A[2], YT), (B[0], YT)), ((B[2], YT), (C[0], YT))]
YLd, YID, YAM = 4.6, 2.85, 1.2
Ld = [box(col(1), YLd, W, ['5-ms', 'lowpass:', 'loudness', 'channel']),
      box(col(2), YLd, W, ['DN across', 'CF (Eq. 3)']),
      box(col(3), YLd, W, ['specific-', 'loudness', 'pattern']),
      box(col(4), YLd, W, ['sum', 'across CF']),
      box(col(5), YLd, W, ['loudness'])]
ID = [box(col(2), YID, W, ['high-SR and', 'low-SR', 'groups per', 'CF (Eq. 5)']),
      box(col(3), YID, W, ['mean rate', 'of each', 'group', '(Eq. 6)']),
      box(col(4), YID, W, ['Poisson', 'counts, sum', 'over CF and', 'groups', '(Eqs. 7, 8)']),
      box(col(5), YID, W, ['intensity', 'JND'])]
AM = [box(col(1), YAM, W, ['300-Hz', 'lowpass']),
      box(col(2), YAM, W, ['modulation', 'filterbank']),
      box(col(3), YAM, W, ['envelope', 'power', 'per CF']),
      box(col(4), YAM, W, ['AM', 'observer']),
      box(col(5), YAM, W, ['AM', 'detection'])]
YJ = (C[1] + max(b[3] for b in Ld)) / 2               # junction between the periphery and the read-outs
xc = (C[0] + C[2]) / 2
lines += [((xc, C[1]), (xc, YJ)), ((xc, YJ), (BUS, YJ)), ((BUS, YJ), (BUS, YAM))]
arrows += [((BUS, YLd), (Ld[0][0], YLd)), ((BUS, YAM), (AM[0][0], YAM))]
for R, y in ((Ld, YLd), (ID, YID), (AM, YAM)):
    for a, b in zip(R, R[1:]):
        arrows.append(((a[2], y), (b[0], y)))
xl = (Ld[0][0] + Ld[0][2]) / 2                         # loudness channel also feeds the fiber groups
lines.append(((xl, Ld[0][1]), (xl, YID))); arrows.append(((xl, YID), (ID[0][0], YID)))
for b in boxes:
    out += ['pltype=rect : aronum=0', f'{b[0]:.3f}\t{b[1]:.3f}', f'{b[2]:.3f}\t{b[3]:.3f}', 'plot']
for p, q in lines:
    out += ['pltype=lines : aronum=0', f'{p[0]:.3f}\t{p[1]:.3f}', f'{q[0]:.3f}\t{q[1]:.3f}', 'plot']
for p, q in arrows:
    out += ['pltype=lines : aronum=1', f'{p[0]:.3f}\t{p[1]:.3f}', f'{q[0]:.3f}\t{q[1]:.3f}', 'plot']
out += ['aronum=0', f'msgdat=yes : mhal=cen : mval=half : msgsiz=-{CAP} : msgcol=0 : msglwt=1']
out += [f'{x:.3f}\t{y:.3f}\t"{s}"' for x, y, s in texts]
open(os.path.join(H, 'fig1_model.plt'), 'w').write('\n'.join(out) + '\n')
# checks: extent and vertical clearance between rows
ext = max(b[2] for b in boxes) - BUS
rows = sorted({round((b[1] + b[3]) / 2, 2) for b in boxes})
print(f'wrote fig1_model.plt; extent {ext:.2f} in on the plot, about {0.84 * ext:.2f} in rendered at 11 pt (scale from the Draft 10 render: 7.62/9.07)')
for b1 in boxes:
    for b2 in boxes:
        if b1 is not b2 and b1[0] < b2[2] and b1[2] > b2[0] and b1[1] < b2[3] + 0.15 and b1[3] + 0.15 > b2[1]:
            print('   boxes closer than 0.15 in:', b1, b2)
