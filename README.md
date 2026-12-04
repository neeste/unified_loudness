# Reproduction code: a compressive auditory front end for loudness, intensity discrimination and amplitude-modulation detection

Shen, Y., and Neely, S. T. "A compressive auditory front end accounts for loudness, intensity discrimination, and
amplitude-modulation detection" (in preparation for J. Acoust. Soc. Am.).

Model of record (2026-12-04): intensity discrimination uses two fiber groups without divisive normalization, with
per-sample saturation and a fixed spontaneous-rate term r = 0.1. Its scripts and result files are in
`scripts/model_of_record/` (see the README there). The scripts elsewhere in this repository reproduce the frozen model
of 2026-12-03 and the variants reported in the Supplementary Material.

This repository reproduces every number, table and figure of the paper and its Supplementary Material from the frozen
model of 2026-12-03 (unified loudness model, Version 12).

## Layout
- `model/`: the frozen model code (MATLAB/Octave). `model/unified/uni_params.m` holds the default parameters
  (Table I); `model/reference/v14_250Hz_4kHz_benchmark.json` holds the v14 periphery of Shen and Neely (2026).
  `model/data/SuppPub2.xlsx` holds the CLS and Leibold et al. (2007) data; `model/data_lit/lit_data.m` the
  digitized intensity-discrimination and AM data.
- `scripts/`: one script per result, grouped by `loudness/`, `id/` (intensity discrimination), `am/` and `figures/`.
  `ul_setup_paths.m` sets the MATLAB/Octave path; `ul_root.m` and `ul_work.m` locate `model/` and `work/`
  (override with the environment variables UL_ROOT and UL_WORK).
- `run_all.sh`: runs everything in order. `scripts/run_parallel.sh`: the same jobs plus the AM-after-DN test, run in
  parallel. `MANIFEST.md` maps each paper item to its script and output.
- `work/` (created on first run): caches and results.

## Requirements
GNU Octave 8 or later or MATLAB R2021a or later (the run scripts use `octave-cli` if it is on the PATH, otherwise
`matlab`), Python 3.9 or later with NumPy and SciPy, and PLT 5.16 for rendering the figures from the pltfiles.

## Running
    ./run_all.sh
Single-core times: loudness fits about 1.5 h, AM caches about 12 h in total (eight independent parts, which can run in
parallel), everything else under 30 min. The intensity-discrimination fit, thresholds in quiet, tables and pltfiles take
about 10 min once the caches exist.

To run the jobs in parallel (restartable; a finished job is skipped on the next start):
    NJ=8 bash scripts/run_parallel.sh
NJ sets the number of parallel jobs (default 4). The full run, including the AM-after-DN test (Sec. IV C 3:
`scripts/am/vset_dngf.m` and `scripts/am/fit_eval_dng2.m` with the frozen ID parameters), took about 1 h on 8 cores.
Job names can be given as arguments to run only those jobs (for example `bash scripts/run_parallel.sh 'A1_am_*'`).
Progress is in `$UL_WORK/logs/progress`.

Rendering (needs PLT; see scripts/figures/README.md):
    cd scripts/figures
    plt -m8 figN.plt | python3 tools/crop_svg.py /dev/stdin figN.svg
    python3 tools/svg_to_pdf.py figN.svg figN pt=11

## Checks
A clean copy reproduced the frozen intensity-discrimination fit (Houtsma 0.10, Florentine 0.52, Viemeister 0.34 dB),
the thresholds in quiet (2.10 dB SPL at 1 kHz), the loudness-duration result (Buus 4.39, Florentine 2.81 dB, identical file), the AM fit on existing caches (2.71, 4.1, 3.5, 3.5 dB) and the pltfiles for Figs. 2, 5 and 7 byte for byte. The AM cache script and the loudness DE fits were started but not rerun to completion (about 12 h and 1.5 h).

Bootstrap CIs (Table S2): `scripts/bootstrap/boot_id.py` (B = 1000, A_sat, w and T_m fixed, 15 s) and `boot_am.py` (B = 2000, seconds) reproduce `results/bootstrap/*.json` from the same seed.

## Octave and MATLAB
The scripts run in GNU Octave and in MATLAB (tested with R2025b; under MATLAB, `scripts/compat_matlab` supplies
`fflush` and `stdout`). The frozen results were computed in Octave. `ul_rng_state` seeds Octave with
`rand('state', seed)` and MATLAB with `rng(seed, 'twister')`, which give different noise tokens for the same seed, so
results that use noise tokens agree only statistically. In a full MATLAB run (2026-12-03) the AM fit selected the same
parameters (n_c 4, A_int 0.01, sigma_m 0.401) with training RMS 2.78 dB (Octave 2.71), SR 4.19 (4.12), D400 3.52
(3.46) and D50 3.33 dB (3.51); the AM curves in Figs. 6 and 7 differ by up to 1.3 dB at single points. The AM bootstrap
(scripts/bootstrap/boot_am.py) on the MATLAB grid gave n_c 2 to 8, against 2 to 4 from Octave; the A_int and sigma_m
intervals were the same. The ID fit gave c 1947.4 (1947.7). Loudness, NEA and duration outputs matched to the printed
digits or to 1e-13, and the pltfiles for Figs. 1 and 4 were byte-identical.

## Data not included
These files are needed by the scripts but are not in this repository. Place them at the paths shown before running.
- `model/data/noise_phases_numpy.mat`: frozen noise phases; regenerate with `python3 model/tools/export_noise_phases.py`.
- `model/results/`: earlier-version results, used by some of the development scripts in `model/`
  (`model/results/v2_step2_jnd.json`, read by the AM fit scripts, is included). Available from the authors.

## License and citation
The code is released under the MIT License (see LICENSE). Cite the article (Shen and Neely, in preparation) and this repository.

## Related publication
Shen, Y., and Neely, S. T. (2026). "Compressive peripheral processing and across-channel suppression models of
loudness bandwidth effects," bioRxiv, https://doi.org/10.64898/2026.11.27.769709.
