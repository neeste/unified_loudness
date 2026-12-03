#!/usr/bin/env python3
"""Make a plain PDF (and a 600-dpi PNG) from a cropped PLT SVG. Removes clip paths and sizes the
background to the cropped page. Usage: svg_to_pdf.py fig_X.svg out_stem [size | pt=N [cap=C]]
size: fraction of the pltfile layout (the SVG driver draws at 0.72). pt=N: capitals drawn with
cap height C (default 0.12) match N-point Arial. Copied from ~/STN/nea/neural-ensemble-averaging."""
import re, subprocess, sys, tempfile, os
src, stem = sys.argv[1], sys.argv[2]
PLT_SVG = 0.72; size = None; opt = dict(v.split('=') for v in sys.argv[3:] if '=' in v)
if 'pt' in opt: size = 0.7163 * float(opt['pt']) / 72 / (1.125 * float(opt.get('cap', 0.12)))
elif len(sys.argv) > 3: size = float(sys.argv[3])
s = open(src).read()
m = re.search(r'viewBox="([-\d. ]+)"', s); x0, y0, w, h = (float(v) for v in m.group(1).split())
n_clip = len(re.findall(r'\sclip-path="url\(#[^"]+\)"', s))
s = re.sub(r'\sclip-path="url\(#[^"]+\)"', '', s)
s = re.sub(r'<clipPath id="[^"]*">.*?</clipPath>\s*', '', s, flags=re.S)
bg = re.search(r'<path style="stroke:none;fill:#FFFFFF;" d="\s*M 0\.0 0\.0L 0\.0 [\d.]+L [\d.]+ [\d.]+L [\d.]+ 0\.0"/>', s)
if bg: s = s[:bg.start()] + f'<path style="stroke:none;fill:#FFFFFF;" d="M {x0} {y0}L {x0} {y0 + h}L {x0 + w} {y0 + h}L {x0 + w} {y0}Z"/>' + s[bg.end():]
k = 1.0
if size is not None:
    k = size / PLT_SVG
    s, n = re.subn(r'<svg width="[\d.]+in" height="[\d.]+in"', f'<svg width="{w/100*k:.3f}in" height="{h/100*k:.3f}in"', s, count=1); assert n == 1
with tempfile.NamedTemporaryFile('w', suffix='.svg', delete=False) as f: f.write(s); tmp = f.name
subprocess.run(['rsvg-convert', '-f', 'pdf', tmp, '-o', stem + '.pdf'], check=True)
subprocess.run(['rsvg-convert', '-d', '600', '-p', '600', tmp, '-o', stem + '.png'], check=True)
os.unlink(tmp)
try:
    from PIL import Image
    im = Image.open(stem + '.png').convert('RGBA'); bgim = Image.new('RGBA', im.size, (255, 255, 255, 255)); bgim.alpha_composite(im); bgim.convert('RGB').save(stem + '.png', dpi=(600, 600))
except ImportError:
    pass
print(f'{stem}.pdf and .png: {w/100*k:.2f} x {h/100*k:.2f} in' + (f' ({size:.4f} of the layout)' if size is not None else '') + f', {n_clip} clip references removed, background {"resized" if bg else "not found"}')
