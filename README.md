# Reproduction code: divisive normalization, intensity discrimination and amplitude-modulation detection

Shen, Y., and Neely, S. T. "Specific-loudness patterns and neural-excitation fluctuations account for intensity
discrimination and amplitude-modulation detection" (submitted to J. Acoust. Soc. Am.).

This repository reproduces every number, table and figure of the paper and its Supplementary Material from the frozen
model of 2026-12-03 (unified loudness model, Version 12).

## Layout
- `model/`: the frozen model code (MATLAB/Octave). `model/unified/uni_params.m` holds the default parameters
  (Table I); `model/reference/v14_250Hz_4kHz_benchmark.json` holds the v14 periphery of Shen and Neely (2025).
  `model/data/SuppPub2.xlsx` holds the CLS and Leibold et al. (2007) data; `model/data_lit/lit_data.m` the
  digitized intensity-discrimination and AM data.
- `scripts/`: one script per result, grouped by `loudness/`, `id/` (intensity discrimination), `am/` and `figures/`.
  `ul_setup_paths.m` sets the MATLAB/Octave path; `ul_root.m` and `ul_work.m` locate `model/` and `work/`
  (override with the environment variables UL_ROOT and UL_WORK).
- `run_all.sh`: runs everything in order. `MANIFEST.md` maps each paper item to its script and output.
- `work/` (created on first run): caches and results.

## Requirements
GNU Octave 8 or later (or MATLAB R2021a or later; replace `octave-cli -q --eval` with `matlab -batch` in
run_all.sh), Python 3.9 or later with NumPy and SciPy, and PLT 5.16 for rendering the figures from the pltfiles.

## Running
    ./run_all.sh
Single-core times: loudness fits about 1.5 h, AM caches about 12 h in total (eight independent parts, which can run in
parallel), everything else under 30 min. The intensity-discrimination fit, thresholds in quiet, tables and pltfiles take
about 10 min once the caches exist.

Rendering (needs PLT; see scripts/figures/README.md):
    cd scripts/figures
    plt -m8 figN.plt | python3 tools/crop_svg.py /dev/stdin figN.svg
    python3 tools/svg_to_pdf.py figN.svg figN pt=11

## Checks
A clean copy reproduced the frozen intensity-discrimination fit (Houtsma 0.10, Florentine 0.52, Viemeister 0.34 dB),
the thresholds in quiet (2.10 dB SPL at 1 kHz), the loudness-duration result (Buus 4.39, Florentine 2.81 dB, identical file), the AM fit on existing caches (2.71, 4.1, 3.5, 3.5 dB) and the pltfiles for Figs. 2, 5 and 7 byte for byte. The AM cache script and the loudness DE fits were started but not rerun to completion (about 12 h and 1.5 h).

Bootstrap CIs (Table S2): `scripts/bootstrap/boot_id.py` (B = 1000, 2.2 min) and `boot_am.py` (B = 2000, seconds) reproduce `results/bootstrap/*.json` from the same seed.

## Data not included
These files are needed by the scripts but are not in this repository. Place them at the paths shown before running.
- `model/data/SuppPub2.xlsx`: categorical loudness scaling and Leibold et al. (2007) data, from the Supplementary
  Material of Shen and Neely (2025). [Authors: give the journal link, or say how to request the file.]
- `model/data/noise_phases_numpy.mat`: frozen noise phases; regenerate with `python3 model/tools/export_noise_phases.py`.
- `model/results/` and `model/reference/`: earlier-version results and the v14 periphery benchmark, used by some
  scripts (for example `scripts/am/am_fit_frozen.m` reads `model/results/v2_step2_jnd.json`). Available from the authors.

## License and citation
The code is released under the MIT License (see LICENSE). Cite the article (Shen and Neely, in preparation) and this repository.

