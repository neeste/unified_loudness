# Draft 7 computations (model without the fiber-group DN, Eq. 6)

Model: periphery v14, L0 lowpass (5 ms), Ar = max(L0,0) + r, x1 = Ar/(1+Ar/A_sat), x2 = w Ar, no Eq. 6.
ID information per CF and group: (d ln x/dL)^2 x, with x the window mean of the per-sample x_g (read-out "ps")
or x_g of the window-mean rate ("wm"). Same objective, data, per-study scales (kF, kV) and Poisson counts
c T_eff x, T_eff = T T_m/(T+T_m), as the frozen model. Scripts in scripts/, outputs in results/.

## 1. Intensity discrimination refit, r = 0.1

### 3 x 3 grid of A_sat and w (c, T_m, kF, kV refitted at each point), per-sample read-out
| A_sat \ w | 0.0025 | 0.005 | 0.01 |
|---|---|---|---|
| 0.5 | 0.158 | 0.191 | 0.257 |
| 1.0083 | 0.149 | **0.152** | 0.183 |
| 2 | 0.157 | 0.151 | 0.162 |

With w free, the best per-sample objective is 0.147 (A_sat 1.0083, w 0.0032). The grid minimum is shallow,
so I kept A_sat 1.0083 and w 0.005 fixed at the frozen values (as in Table S2). This meets the bar: 0.152 < 0.158.

### Fit at A_sat 1.0083, w 0.005, r 0.1
| | frozen (with Eq. 6) | no Eq. 6, per sample | no Eq. 6, window mean |
|---|---|---|---|
| objective | 0.158 | 0.152 | 0.144 |
| RMS Houtsma / Florentine / Viemeister (dB) | 0.10 / 0.52 / 0.34 | 0.13 / 0.52 / 0.32 | 0.12 / 0.47 / 0.32 |
| c | 1947.7 | 685.7 | 509.0 |
| T_m (s) | 0.074 | 0.095 | 0.125 |
| c T_m | 144.6 | 65.0 | 63.4 |
| kF / kV | 0.747 / 1.228 | 0.765 / 1.178 | 0.741 / 1.120 |
| Florentine slopes, 40/65/85 dB (2-200 ms) | -0.39 / -0.44 / -0.43 | -0.36 / -0.45 / -0.47 | -0.33 / -0.46 / -0.48 |
| Viemeister HP / LP penalty at 85 dB (dB) | 2.0 / 2.5 | 2.4 / 2.7 | 2.4 / 2.7 |

Data penalties (Viemeister fits used here) are 6.6 dB (HP) and 2.2 dB (LP), so the HP penalty is still
underpredicted, slightly less so than with Eq. 6. Houtsma tone/noise predictions (20-70 dB):
tone 1.31 1.24 1.12 0.95 0.78 0.61, noise 0.68 0.41 0.47 0.66 0.76 0.63 dB.

### Bootstrap (B = 1000, T_m fixed at 0.0948 s, A_sat and w fixed), 95% CIs
c T_m 65.0 (51.4 to 81.3); c 686 (542 to 858); kF 0.765 (0.656 to 0.890); kV 1.178 (1.037 to 1.346).
For Table S2: these replace the with-Eq. 6 values (c T_m 144.6, CI 121 to 175).

### Thresholds in quiet (dB SPL, 500-ms tones, d' = 1 against the no-signal pattern, same c and T_m)
| f (Hz) | 125 | 250 | 500 | 1000 | 2000 | 3000 | 4000 | 6000 | 8000 |
|---|---|---|---|---|---|---|---|---|---|
| no Eq. 6, r 0.1 | 7.3 | 7.2 | 4.8 | 3.5 | 3.0 | 3.1 | 3.3 | 3.4 | 3.4 |
| frozen (Draft 6) | 5.8 | 5.8 | 3.4 | 2.1 | 1.6 | 1.7 | 1.9 | 1.9 | 1.8 |
| ISO 389-2, IEC 711 | 28.0 | 17.5 | 9.5 | 5.5 | 11.5 | 13.0 | 15.0 | 16.0 | 15.5 |

Temporal integration at 1 kHz (re 500 ms), 5/10/20/50/100/200/1000 ms: 18.7, 11.5, 6.6, 3.0, 1.5, 0.6, -0.2 dB;
slope 5 to 100 ms -12.8 dB per decade. The window-mean read-out gives thresholds 0.2 dB higher.

## 2. AM fit and held-out predictions, DC variance without the Eq. 6 Jacobian
DC variance I = sum_g g_g^2 x_g (s2_nodn.m), with c, T_m from section 1. AM features as in the frozen run
(Octave caches). The grid was run in three parts (c = 2, 4, 8); the best point is the same as the frozen run.
| | frozen (s2 with Eq. 6) | no Eq. 6 |
|---|---|---|
| best c, A_int, sigma_m | 4, 0.01, 0.401 | 4, 0.01, 0.401 |
| training RMS (dB) | 2.71 | 2.70 |
| Viemeister / Dau 3 / 31 / 314 Hz / Fig. 9 masking | 2.70 / 3.23 / 3.20 / 1.85 / 2.32 | 2.68 / 3.22 / 3.19 / 1.86 / 2.32 |
| held-out Shen and Richards / Dau 400 ms / Dau 50 ms | 4.11 / 3.46 / 3.51 | 4.16 / 3.47 / 3.48 |

Removing Eq. 6 from the DC noise changes AM results by 0.05 dB or less.

## 3. Fig. 8 information shares without Eq. 6
Fraction of the total ID information (sum over CF) carried by the high-SR group, and its CF spread:
| stimulus, level | high-SR share, no Eq. 6 | with Eq. 6 (Draft 6) | fraction at CF > 1.9 kHz, no Eq. 6 | peak CF (Hz) |
|---|---|---|---|---|
| 1-kHz tone, 40 dB | 0.89 | 0.79 | 0.00 | 1357 |
| 1-kHz tone, 80 dB | 0.76 | 0.69 | 0.67 | 472 |
| noise, 40 dB | 0.92 | 0.70 | 0.27 | 163 |
| noise, 80 dB | 0.003 | 0.00 | 0.56 | 7415 |

The qualitative picture is unchanged: at 80 dB the tone's information moves to the spread-of-excitation edges
and the noise's information moves almost entirely to the low-SR group.

## 4. NEA on the time-averaged rate (new Table III row)
W = sum_k mean_t L0_k / max_k mean_t L0_k (max over CF of the time-averaged pattern), N = sum W^-w0;
w0 refitted (differential evolution, same objective). Scripts nea_cache_avg.m, nea_run_avg.m.
| Model | BT_qoct | BT_1oct | UW_20Hz | UW_100Hz | UW_qoct | UW_1oct | all | Leibold zero refit | w0 |
|---|---|---|---|---|---|---|---|---|---|
| DN on time-averaged rate | 1.84 | 1.56 | 1.16 | 1.78 | 1.97 | 1.50 | 1.66 | 1.91 | |
| DN per sample (frozen) | 1.98 | 1.62 | 1.02 | 1.81 | 1.97 | 1.56 | 1.69 | 1.98 | |
| NEA per sample | 2.06 | 1.78 | 1.13 | 1.60 | 1.90 | 1.15 | 1.64 | 4.03 | 0.693 |
| **NEA on time-averaged rate** | 1.90 | 1.80 | 1.13 | 1.57 | 1.88 | 1.20 | 1.61 | 3.22 | 0.618 |

w0 0.618, as expected (about 0.62). The existing nea_predict mode -1 (mean of the instantaneous across-CF max)
is not this: it gives w0 0.694, the same as per sample.

## 5. Spontaneous rate, 0.1 to 0.3, against ISO 389-2 (1 kHz, 500 ms, 5.5 dB SPL)
ID refitted at each r (c, T_m, kF, kV; A_sat and w fixed), then the 1-kHz threshold. Per-sample read-out.
| r | 0.10 | 0.15 | 0.20 | 0.25 | 0.30 |
|---|---|---|---|---|---|
| A_sat 1.0083, w 0.005: objective | 0.152 | 0.161 | 0.172 | 0.185 | 0.198 |
| 1-kHz threshold (dB SPL) | 3.5 | 4.2 | 4.8 | 5.2 | 5.6 |
| T_m (s) | 0.095 | 0.092 | 0.089 | 0.087 | 0.084 |
| A_sat 1.0083, w 0.0025: objective | 0.149 | 0.148 | 0.151 | 0.156 | 0.163 |
| 1-kHz threshold | 3.2 | 3.9 | 4.4 | 4.8 | 5.2 |
| A_sat 2, w 0.005: objective | 0.151 | 0.157 | 0.163 | 0.170 | 0.178 |
| 1-kHz threshold | 4.5 | 5.1 | 5.6 | 6.0 | 6.3 |

The fit stays non-degenerate throughout (T_m 0.084 to 0.095 s, c and T_m both finite, no parameter at a bound).
With the frozen groups, 5.5 dB SPL needs r of about 0.29, at an objective of 0.196 (worse than 0.158).
Reaching 5.5 dB at an objective near 0.158 needs other groups: A_sat 2, w 0.005 at r about 0.19 (0.163), or
w 0.0025 at r about 0.34 (extrapolated, about 0.17). Recommendation: keep r = 0.1 and state the 1-kHz
threshold as 3.5 dB SPL, 2 dB below the ER-3A reference; the model has no middle- or outer-ear transfer.

ISO 389-2:1994 check: a second text extraction of the standard's sample pages (iTeh preview, Table 1) gives the
IEC 711 column 125: 28.0, 250: 17.5, 500: 9.5, 750: 6.0, 1000: 5.5, 1500: 9.5, 2000: 11.5, 3000: 13.0,
4000: 15.0, 6000: 16.0, 8000: 15.5 dB SPL, with interpolated 400 Hz 13.0 and 630 Hz 7.5. The 500-Hz value 9.5
is consistent with its neighbours. Both sources are OCR of the same preview, so a final check against a
licensed copy is still advised before citing.

## 6. Fig. 8 redraw
make_fig8.py writes fig8_mechanism.plt (PLT, plt_common conventions) and fig8_preview.png (matplotlib preview;
render the PLT file on the Mac). Model without Eq. 6, groups A_sat 1.0083, w 0.005, r 0.1.
- (a, b) 1-kHz tone, per-CF window mean of log10 x1 (high-SR) and log10 x2 (low-SR); (d, e) the same for noise.
- (c, f) log10 of the information fraction per channel (total over CF and both groups = 1 at each level);
  high-SR as plain lines, low-SR as lines with open circles. Log axis so that the 80-dB high-SR curve in (f)
  is visible (it lies near 10^-4 to 10^-5).
- 40 dB SPL solid, 80 dB SPL dashed in every panel. CF ticks at 0.1, 1 and 10 kHz only. Panel gaps 0.75 in
  horizontal, 0.6 in vertical. Panel letters only.
- No before/after DN coding: without Eq. 6 there is no fiber-group DN, so the caption should say the patterns are
  the fiber-group rates that enter the Poisson read-out.

Draft caption: "Fig. 8. Fiber-group rate patterns and intensity information without fiber-group normalization.
Top row, 1-kHz tone; bottom row, 100 to 8000 Hz noise; 500-ms stimuli. (a, d) High-SR group rate x1; (b, e)
low-SR group rate x2 (window means, log scale). (c, f) Information per channel, (d ln x/dL)^2 x, as a fraction
of the total over channels and groups; lines without symbols, high-SR group; lines with circles, low-SR group.
Solid lines, 40 dB SPL; dashed lines, 80 dB SPL."

## 7. Dau et al. (1997b) model baseline for the held-out 400- and 50-ms TMTFs
Source: Dau et al. (1997b) Fig. 10 (simulated TMTFs, broadband 0-6 kHz carrier, 65 dB SPL), digitized from the
300-dpi raster in the uploaded PDF (filled-marker centroids; y scale from the frame at 0 and -30 dB; about 0.2 dB).
Our held-out data are subject TD of their Fig. 9 (they match TD to 0.05 dB). Values in results/dau97b_baseline.json.

| fm (Hz) | 2.5 | 5 | 10 | 20 | 40 | 80 | 160 | 320 | 640 |
|---|---|---|---|---|---|---|---|---|---|
| data, 400 ms (TD) | -19.0 | -22.5 | -23.5 | -21.5 | -21.5 | -20.0 | -17.3 | -13.5 | -8.5 |
| Dau 1997b model, 400 ms | -22.0 | -25.2 | -26.0 | -25.0 | -24.0 | -22.3 | -20.0 | -16.5 | -9.8 |
| this model (no Eq. 6), 400 ms | -24.6 | -24.3 | -23.7 | -18.5 | -16.0 | -15.3 | -14.1 | -12.5 | -7.4 |
| data, 50 ms (TD) | | | | -16.3 | -15.2 | -14.0 | -10.9 | -7.4 | -3.5 |
| Dau 1997b model, 50 ms | | | | -18.0 | -16.0 | -14.5 | -13.0 | -9.5 | -4.1 |
| this model (no Eq. 6), 50 ms | | | | -19.4 | -15.8 | -14.2 | -13.0 | -12.5 | -9.2 |

RMS model minus data (dB):
| | 400 ms | 50 ms | pooled |
|---|---|---|---|
| Dau 1997b model | 2.68 | 1.46 | 2.27 |
| this model, no Eq. 6 (frozen with Eq. 6) | 3.47 (3.46) | 3.48 (3.51) | 3.48 |

The Dau 1997b error is mostly a constant offset (mean model minus data -2.6 dB at 400 ms, -1.3 dB at 50 ms; RMS
after removing the offset 0.57 and 0.70 dB). Our error is a shape error: at 400 ms we are too sensitive at 2.5 Hz
and not sensitive enough from 20 to 160 Hz; at 50 ms we are too sensitive at 320 and 640 Hz (by 5 to 6 dB). Note that
for Dau et al. these conditions are a demonstration with the 1997a parameters, not a fit, but they were run on
the same subjects and stimuli; for us they are held out from a fit on other studies.
