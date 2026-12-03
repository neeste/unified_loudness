# Unified loudness model: MATLAB port of SuppPub3.py (Part A)

Port of the v14 primary analysis in `SuppPub3.py` (Shen and Neely, bioRxiv
10.64898/2026.11.27.769709) to MATLAB. Written to run in base MATLAB with no
toolboxes, and also in GNU Octave 8 or later. This is step 1 of the unified
loudness DV plan: confirm the port reproduces Table S2 before any model changes.

## Contents

| Path | Purpose |
| --- | --- |
| `verify_forward_model.m` | Evaluates every model at the parameters SuppPub3.py fitted (from `reference/*.json`) and reports the largest difference from Python. No fitting. |
| `run_benchmark.m` | Full Part A: periphery fit (or published periphery), nine read-outs fitted by differential evolution, Table S2 metrics, matched-periphery audit, comparison with Table S2 v14. |
| `src/` | Functions. `ul_build_gammatone_envelopes` (60-channel gammatone), `ul_periph_rate` (Eq. 1), `ul_readout_nea` (Eq. 2, M1a/M1b), `ul_readout_dn_eq2` (Eq. 3, M2c), `ul_readout_vcn` (M2a/M2b), `ul_apply_mfb` (M3a/M4b/M5), `ul_models` (model table), optimizers. |
| `data/SuppPub2.xlsx` | Data workbook (read with `unzip` and `regexp`, no Spreadsheet toolbox). |
| `data/noise_phases_numpy.mat` | The NumPy (PCG64) random phases SuppPub3.py uses for the noise tokens. MATLAB cannot reproduce NumPy's generator, so exact stimuli need this file. Regenerate with `tools/export_noise_phases.py`. |
| `reference/v14_250Hz_4kHz_benchmark.json` | Output of a fresh SuppPub3.py run (Python 3.9.25, NumPy 1.26.4, SciPy 1.12.0). |

## Running

```matlab
cd unified-loudness-matlab
verify_forward_model                 % about 1 min
periph_mode = 'python'; run_benchmark  % central fits on the published periphery
periph_mode = 'fit';    run_benchmark  % also refit the periphery (see caveat)
```

Other options for `run_benchmark` (set as variables first): `phase_mode = 'native'`
draws new noise tokens with the MATLAB generator; `do_matched = false` skips
the matched-periphery audit.

## Port decisions

* `numpy.hanning` is reproduced explicitly; MATLAB `hanning` omits the end zeros.
* `numpy.interp` is reproduced in `ul_np_interp`; `interp1` rejects the repeated
  sample points that the running-maximum tone growth can produce.
* Envelopes are rounded to single precision, as the Python cache stores float32.
* SciPy's L-BFGS-B and differential evolution are replaced by
  `ul_minimize_bounded` (projected BFGS, same finite-difference step and
  tolerances) and `ul_differential_evolution` (best1bin, Latin hypercube,
  popsize 6, maxiter 40, tol 1.5e-3, polish). Set `opts.use_fmincon = true` in
  `ul_minimize_bounded` to use fmincon if the Optimization Toolbox is present.

## Not yet ported

Cluster bootstrap and M2c parameter CIs, LOFO CV, Dau-loop diagnostic, 1-s
convergence check, UW level control, the 6-kHz Part B, figures, and SuppPub4.py.

## Unified loudness DV model (stages 4 to 6)

Code in `unified/`, drivers at the top level. Periphery (stages 1 to 3) is the
published v14 fit, unchanged.

| Stage | Function | Notes |
| --- | --- | --- |
| 4a loudness channel | `uni_frontend` | first-order lowpass of the Eq. 1 rate, time constant `tau0` |
| 4b modulation channels | `uni_frontend` | 150-Hz first-order Butterworth, then complex one-pole resonators, Q = 1, 4 to 128 Hz; same coefficients as AMT 1.6.0 `modfilterbank` (`b = 1 - e0`, `a = [1, -e0 exp(i w0)]`); fm > CF/4 excluded |
| 4c normalization | `uni_frontend` | envelope power / (loudness-channel mean)^2 |
| 5 NEA pooling | `uni_pool_loudness`, `uni_pool_mod` | Eq. 2 per channel; loudness channel pooled at every time sample, then peak or mean |
| 6 decision | `uni_dprime`, `uni_dprime_stats` | log read-outs, sigma_0 and sigma_m, plus token variance; `loudness` task uses j = 0, `detect` uses all; `profile` variant sums d'^2 over CF |

| Driver | Validation step |
| --- | --- |
| `run_step0_cls_gate.m` | 0: CLS fit with the lowpass loudness channel, w0 refit per tau0 |
| `run_step1_duration.m` | 1: threshold and loudness versus duration |
| `run_step2_jnd.m` | 2: intensity JNDs (tone, broadband noise), sigma_0; also two post hoc noise rules and the profile variant |
| `run_step3_tmtf.m` | 3: broadband TMTF, sigma_m |
| `run_step45_predictions.m` | 4 and 5: narrowband TMTFs and modulation masking (no refit) |

Steps 1 to 5 compare against approximate literature summaries written into
each script, not digitized data. Replace them with digitized data before
drawing conclusions from small differences.

## Version 2: runs against digitized literature data

Drivers `run_v2_step1_tin.m`, `run_v2_step2_jnd.m`, `run_v2_step3_tmtf.m` and
`run_v2_step45.m` (part 'step4' or 'step5') use `data_lit/lit_data.m`.
Shared setup is in `unified/uni_v2_setup.m` (tau0 = 5 ms, mean read-out, w0 = 0.693).
Results are in `results/v2_*.json`; Octave logs are in `results_octave/`.

Data sources (digitized from vector figures):
- Viemeister (1979) TMTF, Dau et al. (1997a) narrowband TMTF means and Houtsma et al. (1980)
  intensity JNDs, taken from Jepsen et al. (2008).
- Dau et al. (1997a) Fig. 9 (modulation masking).
- Tone in noise versus duration: Dau et al. (1997b) Fig. 6 (after Houtgast 1989) and Fig. 9; Jepsen et al. (2008) Fig. 4.
- Jesteadt et al. (1977) was not available in vector form; Houtsma et al. (1980) was used for JNDs.

Duration alternatives: `run_step0b_preint.m` / `run_step1b_duration.m` (integration before Eq. 1)
and `run_step0c_adapt.m` / `run_step1c_adapt.m` (feed-forward adaptation, `unified/uni_rate.m`).

Separate long-term read-out after NEA: `run_step1d_postcn.m` with `unified/uni_loudness_postcn.m`
(leaky integration of N(t)^p after NEA, then peak; the CLS read-out is unchanged).

## Version 3

- `run_v3_duration_fit.m`: fits tauL and p of the post-NEA long-term read-out to Buus et al. (1999) Fig. 8.
- `run_v3_florentine_check.m`: predicts Florentine et al. (1996) 5/30 and 30/200 ms summaries and does a joint fit.
- `run_v3_cache.m` (part = step3, step4 or step5) caches per-token linear read-outs; `run_v3_fit.m` fits the
  additive envelope-power floor Aint (`unified/uni_stats_floor.m`) and sigma_m, then predicts steps 3 to 5.
- New data in `data_lit/lit_data.m`: D.buus99, D.flor96.

## Version 4 (Dau modulation data)

- `unified/uni_frontend.m`: options `P.mod_dc0` (zero at DC in each modulation filter, gain 1 at fm) and
  `P.seg_s` (envelope power in segments, `R.Aseg`).
- `run_v5_cache.m` caches per-token, per-segment powers (DC zero, 50-ms segments).
- Decision rules in `unified/uni_dprime_cov.m`: 'indep', 'cov' (ideal observer with token covariance, Woodbury), 'max'.
- Fits: `run_v4_mfb_fit.m` (v3 front end), `run_v5_mfb_fit.m` (fixed windows), `run_v5_cyc_fit.m` and
  `run_v5_cyc_cov_fit.m` (window of about c cycles per channel), `run_v5_mfb_fit_ext.m` (larger floor).
- Best: covariance rule, about 2 cycles per channel, Aint 0.032, sigma_m 0.251: 3.5 dB RMS over five data sets.
- Set OMP_NUM_THREADS=1 when running several fits in parallel.

## Version 5

- `unified/uni_frontend.m`: `P.mod_hp_ratio` (first-order highpass at ratio x fm, replaces the pure DC zero),
  `P.mfb_type = 'sfie'` (SFIE-like IC rate stages; `sfie_c` = 0.09 gives tau_ex = 0.09/BMF, `sfie_ti`, `sfie_d`, `sfie_S`).
- Caches: `run_v6_cache.m` (linear MFB, highpass at fm/2), `run_v7_cache.m` (SFIE).
- `run_v6_fit.m` (tag 'v6' or 'v7'; pooled = true for the pooled-loudness DV) stores the full error grid;
  `src/report_fit_grid.m` prints the free fit, the Aint ridge and the sigma_m = sigma_0 fit; `src/dv_table.m` the per-task DV comparison.
- `run_v6_step2_jnd.m`: JND noise rules incl. 'mixed' (input-referred plus count-like noise).

## Version 6

- `unified/uni_sfie.m`, CN stage (`P.sfie_cn`) in `uni_frontend.m`; `unified/uni_am_stats_multi.m` caches several
  front-end variants per periphery pass; `run_v8_cache.m` (8 SFIE variants, list in results/v8_variants.txt),
  fitted with `run_v6_fit.m` (tag 'v8_<n>').
- `run_bootstrap_dv.m`: B = 1000 bootstrap of dBIC per task.
- Held-out: `run_v9_heldout_sr.m` (Shen and Richards 2013), `run_v9_heldout_dau97b.m` (Dau 1997b Fig. 9).
- `run_v10_nb31_tokens.m`: 31-Hz band with 48 tokens (token-sampling test).

## Version 7 (48 tokens)

- `run_v11_cache.m` (parts step3_1..3, step4_1..3, step5; 48 tokens; linear + 4 SFIE variants), merged with
  `src/merge_v11_step3.m` and `src/merge_v11_step4.m`; variants listed in results/v11_variants.txt.
- `run_v11_fit.m`: as run_v6_fit with precomputed covariances (`unified/uni_cov_prep.m`, `unified/uni_dprime_prep.m`).
- `run_v11_step2_jnd.m` (48 noise tokens); `run_bootstrap_dv.m` with tag='v11_1', jarr='v11_step2_arrays.mat'.
- Held-out with 48 tokens: `run_v12_heldout_sr.m`, `run_v12_heldout_dau97b.m`.
- Final linear-MFB parameters: window 4 cycles, Aint 0.01, sigma_m 0.401, sigma_0 0.616 (2.82 dB RMS).

## Version 12: divisive normalization as the default loudness pooling (2026-12-02)

- `unified/uni_params.m`: `P.l_pool = 'dn'` (default) pools the loudness channel L0 across CF with local divisive
  normalization (JASA EL Eq. 3, `src/ul_readout_dn_eq2.m`) at every time sample: p = 2.117, sigma = 3.51 ERB,
  s0 = 10^0.592 (`dn_p`, `dn_sigma`, `dn_log_s0`; fitted to CLS on the v14 periphery, tau0 5 ms, mean read-out).
  `P.l_pool = 'nea'` restores Eq. 2 (NEA, weight w0).
- `unified/uni_frontend.m`: with 'dn', `R.Ns` holds the DN-pooled loudness divided by dz and `R.Mx` is Inf, so
  `uni_pool_loudness` returns it unchanged (W = 1); the linear sum is in `R.Ns_lin`. Per-CF outputs
  (`R.dc`, `R.A`) are unchanged, so the profile modulation observer is unaffected.
- `unified/uni_cls_cache.m` (reconstructed; uses `uni_frontend`, so it follows `l_pool`) and
  `unified/uni_feat_pooled_dn.m` (pooled DV with DN on the loudness term).
- Check (v14 periphery): CLS 1.69 dB with DN, 1.64 dB with NEA (w0 0.693); Leibold zero refit 1.98 vs 4.03 dB;
  loudness versus duration (long-term read-out refit) Buus 1999 4.29 vs 5.15 dB, joint with Florentine 1996 3.69 vs 4.20 dB.
- `tools/dn/`: fitting and evaluation scripts for the DN read-outs (per-sample, time-averaged, global pool) and
  `dn_stage.m` (DN applied per CF to the rate before both the loudness and modulation channels; under test).
- Intensity discrimination (`unified/uni_id_poisson.m`, added 2026-12-02): Poisson spike-count noise on two fiber
  groups per CF (high-SR x1 = A/(1 + A/Asat), low-SR x2 = w A). With `P.id_read = 'dng'` (default) each group
  passes through the same DN (p, sigma, s0 above; each group normalized by its own pooled rate) before spike
  generation: c 412.8, Tm 0.103 s, Asat 3.655, w 0.0214; RMS Houtsma 0.13, Florentine 0.44, Viemeister 0.31 dB.
  `P.id_read = 'sat2'` is the same rule without DN (c 169.4, Tm 0.121, Asat 2.07, w 0.0106; 0.12 / 0.47 / 0.30).
  Florentine and Viemeister need per-study level scales (0.69 and 1.12 for 'dng'). The CLS response variance is
  a separate category-criterion model.
- AM through the fiber-group DN (`tools/dn/uni_adapt.m` type 'dng', `vset_dng.m`, `fit_eval_dng2.m`): modulation
  features after DN fit worse (best 3.07 dB train, SR 6.9 dB, vs 2.70 and 4.2), so AM features stay before DN.
- Spontaneous rate (2026-12-03): `P.id_spont = 0.1` (rate units) is added to A before the fiber groups; ID refit
  c 1344.7, Tm 0.106 s, Asat 1.008, w 0.0050 (Houtsma 0.10, Florentine 0.45, Viemeister 0.34 dB). Threshold in quiet
  at 1 kHz 2.2 dB SPL; temporal-integration slope -12.4 dB/decade.
- DN per time sample for ID (2026-12-03): `P.id_time = 'sample'` (default; inputs are L0 time series) with
  `P.id_dng` = [1947.7 0.074 1.0083 0.0050]: Houtsma 0.10, Florentine 0.52, Viemeister 0.34 dB; 1-kHz threshold
  2.1 dB SPL, temporal-integration slope -12.2 dB/decade. `'mean'` keeps the window-mean form (`P.id_dng_mean`).
