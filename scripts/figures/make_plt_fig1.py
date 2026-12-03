#!/usr/bin/env python3
"""Fig. 1 model diagram as fig1_model.plt (after RC_src/plt/plots/blockdiagram.plt): no axes,
data coordinates in inches, plain boxes and arrows, one lettering size, no fills.
Edit this generator, not the pltfile."""
import os
H = os.path.dirname(os.path.abspath(__file__))
CAP, LWT = 0.12, 1.5
LS = 1.7 * CAP                      # line pitch inside a box
W, G = 1.5, 0.33                    # box width, gap (arrow length)
X1, BUS = 0.45, 0.2                 # first column, bus x
col = lambda k: X1 + (k - 1) * (W + G)
out = ['; fig1_model.plt  written by make_plt_fig1.py', 'head=0',
       'xaxis=0 : yaxis=0 : taxis=0 : raxis=0',
       'xllc=0.1 : yllc=0.3 : xlen=9.5 : ylen=7.2 : xmin=0 : xmax=9.5 : ymin=0 : ymax=7.2',
       f'pltcol=0 : pltlwt={LWT} : arosiz=0.7']
boxes, texts, arrows, lines = [], [], [], []
def box(x, yc, w, lab):
    h = len(lab) * LS + 0.25
    boxes.append((x, yc - h / 2, x + w, yc + h / 2))
    y = yc + (len(lab) - 1) * LS / 2
    for s in lab:
        texts.append((x + w / 2, y, s)); y -= LS
    return (x, yc - h / 2, x + w, yc + h / 2)
# periphery, left to right along the top
YT = 6.3
A = box(col(1), YT, W, ['stimulus'])
B = box(col(2), YT, W, ['gammatone', 'filterbank,', 'Eq. 1', 'compression,', '60 CF channels'])
C = box(col(3), YT, W, ['lowpass rate:', 'neural-', 'excitation', 'pattern'])
arrows += [((A[2], YT), (B[0], YT)), ((B[2], YT), (C[0], YT))]
# three read-outs, each a row fed from a bus on the left
rows = [(4.65, [(2, ['divisive', 'normalization', 'across CF', '(Eq. 3)']), (3, ['specific-', 'loudness', 'pattern']),
                (4, ['sum', 'across CF']), (5, ['loudness'])]),
        (3.0, [(1, ['high-SR', '(saturating)', 'and low-SR', 'groups per CF,', 'spontaneous', 'rate']),
               (2, ['divisive', 'normalization', 'of each', 'group']), (3, ['specific-', 'loudness', 'patterns']),
               (4, ['Poisson', 'spike', 'counts']), (5, ['intensity', 'discrimination'])]),
        (1.5, [(3, ['modulation', 'filterbank']), (4, ['AM', 'observer']), (5, ['AM', 'detection'])])]
YJ = 5.35                           # junction level between the periphery and the read-outs
xc = (C[0] + C[2]) / 2
lines += [((xc, C[1]), (xc, YJ)), ((xc, YJ), (BUS, YJ)), ((BUS, YJ), (BUS, rows[-1][0]))]
for yc, bx in rows:
    R = [box(col(k), yc, W, lab) for k, lab in bx]
    arrows.append(((BUS, yc), (R[0][0], yc)))
    for a, b in zip(R, R[1:]):
        arrows.append(((a[2], yc), (b[0], yc)))
for b in boxes:
    out += ['pltype=rect : aronum=0', f'{b[0]:.3f}\t{b[1]:.3f}', f'{b[2]:.3f}\t{b[3]:.3f}', 'plot']
for p, q in lines:
    out += ['pltype=lines : aronum=0', f'{p[0]:.3f}\t{p[1]:.3f}', f'{q[0]:.3f}\t{q[1]:.3f}', 'plot']
for p, q in arrows:
    out += ['pltype=lines : aronum=1', f'{p[0]:.3f}\t{p[1]:.3f}', f'{q[0]:.3f}\t{q[1]:.3f}', 'plot']
out += ['aronum=0', f'msgdat=yes : mhal=cen : mval=half : msgsiz=-{CAP} : msgcol=0 : msglwt=1']
out += [f'{x:.3f}\t{y:.3f}\t"{s}"' for x, y, s in texts]
open(os.path.join(H, 'fig1_model.plt'), 'w').write('\n'.join(out) + '\n')
print('wrote fig1_model.plt')
