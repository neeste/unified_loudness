#!/usr/bin/env python3
"""Export the NumPy random noise phases used by SuppPub3.py to a .mat file.

SuppPub3.py draws the flat-noise phases with numpy.random.default_rng(seed)
(PCG64). MATLAB and Octave cannot reproduce that stream, so the exact
reproduction mode of the port reads the phases from this file.

Usage:  python3 export_noise_phases.py [out.mat]
Needs NumPy and SciPy (scipy.io.savemat) only.
"""
import sys
import numpy as np
from scipy.io import savemat

FS, DUR = 32000.0, 0.5
N_SAMP = int(FS * DUR)
FREQS = [250, 500, 750, 1000, 1500, 2000, 3000, 4000, 6000, 8000]
N_TOK = 10
ff = np.fft.rfftfreq(N_SAMP, d=1.0 / FS)

out = {}
for j, fc in enumerate(FREQS):
    for tok in range(N_TOK):
        for band, bw, seed in (("q", 0.25, 1000 * j + tok), ("o", 1.00, 2000 * j + tok)):
            fL, fH = fc * 2.0 ** (-bw / 2.0), fc * 2.0 ** (bw / 2.0)
            n = int(np.sum((ff >= fL) & (ff <= fH)))
            rng = np.random.default_rng(seed)
            out[f"{band}_s{seed}"] = rng.uniform(0.0, 2.0 * np.pi, size=n)
path = sys.argv[1] if len(sys.argv) > 1 else "noise_phases_numpy.mat"
savemat(path, out, do_compression=True)
print(f"wrote {len(out)} phase vectors to {path}")
