"""Shared PLT frame writer for the manuscript figures (conventions of make_plt_fig_id.py and README.md).
A frame is a dict: x0, y0 (lower-left, inches), w, h, xmin, xmax, ymin, ymax, xannot, yannot (lists of
(value, label) with label None for a bare tick), xlabel, ylabel, title, series. A series is a dict:
kind 'sym' or 'line', x, y, symbol (1, 2, 3...) or lintype (0 solid, 2 dashed, 1 dotted)."""
CAP, LWT, SYM = 0.12, 1.5, 1.0
DASH = {2: 3}   # PLT lintype 2 prints as near-dots at this size; 3 reads as dashed

def _ann(a, show):
    out = []
    for v, lab in a:
        out.append(f'{v:g},{lab}' if (show and lab is not None) else f'{v:g},$')
    return ' '.join(out)

def _rows(x, y, F):
    pts = [(a, b) for a, b in zip(x, y) if a is not None and b is not None
           and F['xmin'] <= a <= F['xmax'] and F['ymin'] <= b <= F['ymax']]
    return '\n'.join(f'{a:.6g}\t{b:.6g}' for a, b in pts) + '\nplot'

def frame(F):
    s = [f"xllc={F['x0']:.3f} : yllc={F['y0']:.3f} : xlen={F['w']:.3f} : ylen={F['h']:.3f}",
         f"xmin={F['xmin']:g} : xmax={F['xmax']:g} : xcyc=0 : xint=1 : ymin={F['ymin']:g} : ymax={F['ymax']:g} : ycyc=0 : yint=1 : yhor=yes",
         'xannot= ' + _ann(F['xannot'], F.get('xnum', True)),
         'yannot= ' + _ann(F['yannot'], F.get('ynum', True)),
         'ticdir=in : clip=yes', f'annsiz=-{CAP} : labsiz=-{CAP}',
         f"xlabel={F.get('xlabel', '')}", f"ylabel={F.get('ylabel', '')}"]
    for S in F['series']:
        if S['kind'] == 'sym':
            s += [f"pltype=sym : symbol={S.get('symbol', 1)} : pltcol=0 : symsiz={SYM} : pltlwt={LWT}", _rows(S['x'], S['y'], F)]
        else:
            s += [f"pltype=lines : lintype={DASH.get(S.get('lintype', 0), S.get('lintype', 0))} : pltcol=0 : pltlwt={LWT}", _rows(S['x'], S['y'], F)]
    if F.get('title'):
        xm, ym = F['xmin'] + 0.04 * (F['xmax'] - F['xmin']), F['ymax'] - 0.04 * (F['ymax'] - F['ymin'])
        if F.get('title_bottom'):
            ym = F['ymin'] + 0.04 * (F['ymax'] - F['ymin'])
        s += [f"msgdat=yes : mhal=lef : mval={'bot' if F.get('title_bottom') else 'top'} : msgsiz=-{CAP} : msgcol=0 : msglwt=1",
              f"{xm:.6g}\t{ym:.6g}\t\"{F['title']}\""]
    return '\n'.join(s) + '\n'

def write(path, frames):
    out = ['head=0 : clip=yes\n']
    for i, F in enumerate(frames):
        if i:
            out.append('newframe\n')
        out.append(frame(F))
    open(path, 'w').write(''.join(out))
    print('wrote', path)

def grid(nc, nr, w=2.0, h=1.6, gx=0.35, gy=0.45, x0=1.0, y0=1.0):
    """Lower-left corners, row-major from the top row."""
    return [(x0 + c * (w + gx), y0 + (nr - 1 - r) * (h + gy)) for r in range(nr) for c in range(nc)]

def logax(vals):
    import math
    return [(math.log10(v), f'{v:g}') for v in vals]
