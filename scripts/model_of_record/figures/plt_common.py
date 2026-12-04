"""Shared PLT frame writer for the manuscript figures (Draft 14).
A frame is a dict: x0, y0 (lower-left, inches), w, h, xmin, xmax, ymin, ymax, xannot, yannot (lists of
(value, label) with label None for a bare tick), xnum, ynum, xlabel, ylabel, title, title_pos ('tl', 'tr', 'bl',
'br'), series. A series is a dict: kind 'sym' or 'line', x, y, symbol (1 circle, 2 up-triangle, 3 down-triangle),
lintype (0 solid, 2 dashed, 4 dash-dot), optional pt (printed line weight) and symrel (symbol size re default).
PLT restarts its own dash pattern at each vertex, so dense curves drawn with its lintype come out dotted.
Here every non-solid line is drawn as separate solid pieces (as in Fig. 8 of Draft 8). Dotted lines are not used.
check() estimates label extents (character width CW per character at lettering CAP) and reports collisions."""
import numpy as np
CAP = 0.12
# PLT scales line weight and symbol size with the mean side of the frame. STN's measurements of the Draft 12
# renders (11-pt lettering): printed pt = 0.194 * pltlwt * (xlen + ylen)/2 fits all nine figures within 1%, and
# frames (axlwt) print 1.5 times as heavy as plot lines of the same nominal weight.
PT_PER = 0.194                # printed pt per unit pltlwt per inch of the mean frame side
AX_FACTOR = 1.5               # printed frame weight / printed line weight at equal nominal weight
LINE_PT = 0.75                # curves and frames, printed (JASA minimum 0.5 pt)
SYM_REF, SYM_REF_SIDE = 1.0, 2.1   # symsiz 1.0 in a 2.4 x 1.8 in frame (Figs. 3 to 5) sets the printed size
def side(F): return (F['w'] + F['h']) / 2
def lwt_for(F, pt=LINE_PT): return round(pt / (PT_PER * side(F)), 3)
def axlwt_for(F, pt=LINE_PT): return round(pt / (PT_PER * side(F) * AX_FACTOR), 3)
def sym_for(F, rel=1.0): return round(rel * SYM_REF * SYM_REF_SIDE / side(F), 3)
CW = 0.10                                    # estimated advance per character at CAP 0.12 (Fig. 1 render, Draft 10)
PATTERNS = {2: [(0.09, 1), (0.06, 0)],                                   # dashed
            4: [(0.09, 1), (0.045, 0), (0.015, 1), (0.045, 0)]}          # dash-dot
PATTERNS[1] = PATTERNS[4]                                               # no dotted lines

def _ann(a, show):
    return ' '.join(f'{v:g},{lab}' if (show and lab is not None) else f'{v:g},$' for v, lab in a)

def _inside(F, a, b):
    return a is not None and b is not None and a == a and b == b and F['xmin'] <= a <= F['xmax'] and F['ymin'] <= b <= F['ymax']

def _rows(x, y, F):
    pts = [(a, b) for a, b in zip(x, y) if _inside(F, a, b)]
    return '\n'.join(f'{a:.6g}\t{b:.6g}' for a, b in pts) + '\nplot'

def pieces(x, y, F, lintype, step=0.004):
    """Split a curve into solid pieces following PATTERNS[lintype]; lengths in inches on the page."""
    pat = PATTERNS[lintype]; period = sum(p[0] for p in pat)
    x = np.asarray([np.nan if v is None else v for v in x], float); y = np.asarray([np.nan if v is None else v for v in y], float)
    sx = F['w'] / (F['xmax'] - F['xmin']); sy = F['h'] / (F['ymax'] - F['ymin'])
    out = []
    good = ~(np.isnan(x) | np.isnan(y))
    # treat runs of valid points separately
    idx = np.flatnonzero(good)
    if len(idx) < 2: return out
    runs = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
    for r in runs:
        if len(r) < 2: continue
        xr, yr = x[r], y[r]
        t = np.r_[0, np.cumsum(np.hypot(np.diff(xr) * sx, np.diff(yr) * sy))]
        tt = np.r_[np.arange(0, t[-1], step), t[-1]]
        xi, yi = np.interp(tt, t, xr), np.interp(tt, t, yr)
        ph = tt % period; on = np.zeros_like(tt, bool); acc = 0
        for L, s in pat:
            if s: on |= (ph >= acc) & (ph < acc + L)
            acc += L
        ok = on & (yi >= F['ymin']) & (yi <= F['ymax']) & (xi >= F['xmin']) & (xi <= F['xmax'])
        seg = []
        for a, b, k in zip(xi, yi, ok):
            if k: seg.append((a, b))
            elif seg: out.append(seg); seg = []
        if seg: out.append(seg)
    return [s if len(s) > 1 else [s[0], s[0]] for s in out]

TICK = 0.047                  # tick length, inches (PLT's own tick at the default ticsiz)

def _nint(lo, hi, vals):
    """PLT's xint/yint is the number of equal tick intervals from min to max; xannot only places labels.
    Return that number when the annotated values are exactly those ticks, else None (ticks drawn here)."""
    v = sorted(a for a in vals if lo - 1e-9 <= a <= hi + 1e-9)
    if len(v) < 2: return None
    d = v[1] - v[0]; n = (hi - lo) / d if d > 0 else 0
    grid_ok = abs(n - round(n)) < 1e-6 and all(abs((a - lo) / d - round((a - lo) / d)) < 1e-6 for a in v)
    inner = [a for a in v if lo + 1e-9 < a < hi - 1e-9]
    return int(round(n)) if grid_ok and len(inner) == int(round(n)) - 1 else None

def _ticks(F, axis, vals):
    """Inward ticks on both sides of the frame at each value, as solid lines at the frame's printed weight."""
    out = []
    if axis == 'x':
        L = TICK * (F['ymax'] - F['ymin']) / F['h']
        for a in vals:
            if F['xmin'] < a < F['xmax']:
                out += [f"{a:.6g}\t{F['ymin']:.6g}\n{a:.6g}\t{F['ymin'] + L:.6g}\nplot",
                        f"{a:.6g}\t{F['ymax']:.6g}\n{a:.6g}\t{F['ymax'] - L:.6g}\nplot"]
    else:
        L = TICK * (F['xmax'] - F['xmin']) / F['w']
        for b in vals:
            if F['ymin'] < b < F['ymax']:
                out += [f"{F['xmin']:.6g}\t{b:.6g}\n{F['xmin'] + L:.6g}\t{b:.6g}\nplot",
                        f"{F['xmax']:.6g}\t{b:.6g}\n{F['xmax'] - L:.6g}\t{b:.6g}\nplot"]
    return out

def frame(F):
    xv = [v for v, _ in F['xannot']]; yv = [v for v, _ in F['yannot']]
    nx = _nint(F['xmin'], F['xmax'], xv); ny = _nint(F['ymin'], F['ymax'], yv)
    s = [f"xllc={F['x0']:.3f} : yllc={F['y0']:.3f} : xlen={F['w']:.3f} : ylen={F['h']:.3f}",
         f"xmin={F['xmin']:g} : xmax={F['xmax']:g} : xcyc=0 : xint={nx or 1} : ymin={F['ymin']:g} : ymax={F['ymax']:g} : ycyc=0 : yint={ny or 1} : yhor=yes",
         'xannot= ' + _ann(F['xannot'], F.get('xnum', True)),
         'yannot= ' + _ann(F['yannot'], F.get('ynum', True)),
         'ticdir=in : clip=yes', f'annsiz=-{CAP} : labsiz=-{CAP} : axlwt={axlwt_for(F)}',
         f"xlabel={F.get('xlabel', '')}", f"ylabel={F.get('ylabel', '')}"]
    extra = (_ticks(F, 'x', xv) if nx is None else []) + (_ticks(F, 'y', yv) if ny is None else [])
    if extra:
        s += [f"pltype=lines : lintype=0 : pltcol=0 : pltlwt={lwt_for(F)}"] + extra
    for S in F['series']:
        lw = lwt_for(F, S.get('pt', LINE_PT))
        if S['kind'] == 'sym':
            s += [f"pltype=sym : symbol={S.get('symbol', 1)} : pltcol=0 : symsiz={sym_for(F, S.get('symrel', 1.0))} : pltlwt={lw}", _rows(S['x'], S['y'], F)]
        elif S.get('lintype', 0) == 0:
            s += [f"pltype=lines : lintype=0 : pltcol=0 : pltlwt={lw}", _rows(S['x'], S['y'], F)]
        else:
            s += [f"pltype=lines : lintype=0 : pltcol=0 : pltlwt={lw}"]
            for seg in pieces(S['x'], S['y'], F, S['lintype']):
                s += ['\n'.join(f'{a:.6g}\t{b:.6g}' for a, b in seg) + '\nplot']
    if F.get('title'):
        pos = F.get('title_pos', 'bl' if F.get('title_bottom') else 'tl')
        dx, dy = 0.04 * (F['xmax'] - F['xmin']), 0.04 * (F['ymax'] - F['ymin'])
        xm = F['xmin'] + dx if pos[1] == 'l' else F['xmax'] - dx
        ym = F['ymax'] - dy if pos[0] == 't' else F['ymin'] + dy
        s += [f"msgdat=yes : mhal={'lef' if pos[1] == 'l' else 'rig'} : mval={'top' if pos[0] == 't' else 'bot'} : msgsiz=-{CAP} : msgcol=0 : msglwt=1",
              f"{xm:.6g}\t{ym:.6g}\t\"{F['title']}\""]
    return '\n'.join(s) + '\n'

def overlay(texts, W=11.0, H=8.5):
    """A last frame without axes whose data units are inches on the page, for headings outside the frames.
    texts: (x, y, string, mhal) with mhal 'lef', 'cen' or 'rig'; text is vertically centered on y."""
    s = ['xaxis=0 : yaxis=0 : taxis=0 : raxis=0',
         f'xllc=0 : yllc=0 : xlen={W:g} : ylen={H:g} : xmin=0 : xmax={W:g} : ymin=0 : ymax={H:g}']
    for x, y, t, hal in texts:
        s += [f'msgdat=yes : mhal={hal} : mval=half : msgsiz=-{CAP} : msgcol=0 : msglwt=1', f'{x:.3f}\t{y:.3f}\t"{t}"']
    return '\n'.join(s) + '\n'

def write(path, frames, texts=None):
    out = ['head=0 : clip=yes\n']
    for i, F in enumerate(frames):
        if i: out.append('newframe\n')
        out.append(frame(F))
    if texts:
        out.append('newframe\n'); out.append(overlay(texts))
    open(path, 'w').write(''.join(out))
    print('wrote', path)
    check(frames, texts, name=path.split('/')[-1])

def grid(nc, nr, w=2.0, h=1.6, gx=0.35, gy=0.45, x0=1.0, y0=1.0):
    """Lower-left corners, row-major from the top row."""
    return [(x0 + c * (w + gx), y0 + (nr - 1 - r) * (h + gy)) for r in range(nr) for c in range(nc)]

def logax(vals, show=None):
    import math
    return [(math.log10(v), (f'{v:g}' if show is None or v in show else None)) for v in vals]

# ---------------------------------------------------------------- layout check
def _tw(s): return len(s) * CW
def _boxes(F):
    """Estimated page boxes (x0, y0, x1, y1, what) of the labels of one frame."""
    B = []; x0, y0, w, h = F['x0'], F['y0'], F['w'], F['h']
    px = lambda v: x0 + (v - F['xmin']) / (F['xmax'] - F['xmin']) * w
    py = lambda v: y0 + (v - F['ymin']) / (F['ymax'] - F['ymin']) * h
    if F.get('xnum', True):
        for v, lab in F['xannot']:
            if lab is not None: c = px(v); B.append((c - _tw(lab) / 2, y0 - 0.08 - CAP, c + _tw(lab) / 2, y0 - 0.08, f'xtick {lab}'))
    ny = max([len(l) for v, l in F['yannot'] if l is not None] + [0]) if F.get('ynum', True) else 0
    if F.get('ynum', True):
        for v, lab in F['yannot']:
            if lab is not None: c = py(v); B.append((x0 - 0.08 - _tw(lab), c - CAP / 2, x0 - 0.08, c + CAP / 2, f'ytick {lab}'))
    if F.get('xlabel'):
        c = x0 + w / 2; yy = y0 - 0.08 - CAP - 0.12 - (CAP if F.get('xnum', True) else 0)
        B.append((c - _tw(F['xlabel']) / 2, yy, c + _tw(F['xlabel']) / 2, yy + CAP, f"xlabel '{F['xlabel']}'"))
    if F.get('ylabel'):
        c = y0 + h / 2; xx = x0 - 0.08 - ny * CW - 0.12 - CAP
        B.append((xx, c - _tw(F['ylabel']) / 2, xx + CAP, c + _tw(F['ylabel']) / 2, f"ylabel '{F['ylabel']}'"))
    return B

PAD = 0.025                    # labels closer than this are reported as touching
def check(frames, texts=None, name='', maxw=None):
    msgs = []; allb = []
    for i, F in enumerate(frames):
        tag = F.get('title') or f'frame {i}'
        if F.get('ylabel') and _tw(F['ylabel']) > F['h'] + 0.25 and not F.get('ylabel_span'):
            msgs.append(f'{tag}: y label {_tw(F["ylabel"]):.2f} in longer than frame {F["h"]:.2f}')
        if F.get('title'):
            pos = F.get('title_pos', 'bl' if F.get('title_bottom') else 'tl'); tw = _tw(F['title'])
            if 0.04 * F['w'] + tw > F['w'] - 0.03: msgs.append(f'{tag}: title {tw:.2f} in does not fit frame {F["w"]:.2f}')
            # title box in data units, with a margin of 0.03 in
            sx = (F['xmax'] - F['xmin']) / F['w']; sy = (F['ymax'] - F['ymin']) / F['h']
            if pos[1] == 'l': xa, xb = F['xmin'], F['xmin'] + (0.04 * F['w'] + tw + 0.03) * sx
            else: xa, xb = F['xmax'] - (0.04 * F['w'] + tw + 0.03) * sx, F['xmax']
            if pos[0] == 't': ya, yb = F['ymax'] - (0.04 * F['h'] + CAP + 0.05) * sy, F['ymax']
            else: ya, yb = F['ymin'], F['ymin'] + (0.04 * F['h'] + CAP + 0.05) * sy
            for S in F['series']:
                xs = np.asarray([np.nan if v is None else v for v in S['x']], float); ys = np.asarray([np.nan if v is None else v for v in S['y']], float)
                if S['kind'] == 'line' and len(xs) > 1:   # densify
                    t = np.linspace(0, len(xs) - 1, 40 * len(xs)); xs, ys = np.interp(t, np.arange(len(xs)), xs), np.interp(t, np.arange(len(ys)), ys)
                pad = 0.06 * sx if S['kind'] == 'sym' else 0
                hit = (xs >= xa - pad) & (xs <= xb + pad) & (ys >= ya - pad / sx * sy) & (ys <= yb + pad / sx * sy)
                hit &= (ys >= F['ymin']) & (ys <= F['ymax'])
                if hit.any(): msgs.append(f'{tag}: title meets a {S["kind"]} at x={xs[hit][0]:.3g}, y={ys[hit][0]:.3g}')
        for b in _boxes(F): allb.append((i, b))
    rects = [(F['x0'], F['y0'], F['x0'] + F['w'], F['y0'] + F['h'], j) for j, F in enumerate(frames)]
    for i, b in allb:
        for (a0, b0, a1, b1, j) in rects:
            if b[0] < a1 and b[2] > a0 and b[1] < b1 and b[3] > b0:
                msgs.append(f'{frames[i].get("title") or i}: {b[4]} overlaps frame {frames[j].get("title") or j}')
    for k, (i, b) in enumerate(allb):
        for (j, c) in allb[k + 1:]:
            if (b[0] < c[2] + PAD and b[2] + PAD > c[0] and b[1] < c[3] + PAD and b[3] + PAD > c[1]
                    and not (i == j and b[4][:5] == c[4][:5] and b[4][:5] in ('ytick', 'xtick'))):
                msgs.append(f'{frames[i].get("title") or i}: {b[4]} overlaps {frames[j].get("title") or j}: {c[4]}')
    xs = [b[0] for i, b in allb] + [F['x0'] for F in frames]; xe = [b[2] for i, b in allb] + [F['x0'] + F['w'] for F in frames]
    if texts:
        for x, y, t, hal in texts:
            w = _tw(t); a = x - (w / 2 if hal == 'cen' else (w if hal == 'rig' else 0)); xs.append(a); xe.append(a + w)
            for (a0, b0, a1, b1, j) in rects:
                if a < a1 and a + w > a0 and y - CAP / 2 < b1 and y + CAP / 2 > b0: msgs.append(f"text '{t}' overlaps frame {frames[j].get('title') or j}")
            for i, b in allb:
                if a < b[2] and a + w > b[0] and y - CAP / 2 < b[3] and y + CAP / 2 > b[1]: msgs.append(f"text '{t}' overlaps {b[4]}")
    width = max(xe) - min(xs)
    print(f'[{name}] extent {width:.2f} in on the plot; {len(msgs)} issue(s)')
    for m in msgs: print('   ', m)
    return msgs
