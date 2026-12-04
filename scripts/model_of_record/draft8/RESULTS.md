# Draft 8 reruns on the model of record

Model of record: no fiber-group normalization (no Eq. 6), r 0.1, u_sat (A_sat) 1.0083, beta (w) 0.005,
per-sample read-out; c 685.7, T_m 0.0948 s, kF 0.765, kV 1.178 (Draft 7). Scripts in scripts/, outputs in results/.

## 1. Sec. V F 1, high-pass noise analysis
Tone (160 ms) in quiet and in HP noise (1900 to 10000 Hz, -25 dB/Hz re the tone level), 24 noise tokens.
Information per CF and group (d ln x/dL)^2 x, summed over CF. "Kept" = information from CFs at or below
1.9 kHz in HP noise relative to the same CFs in quiet. Results in results/hp_info.json.

950-Hz tone (Viemeister conditions)
| L (dB SPL) | 60 | 65 | 70 | 75 | 80 | 85 |
|---|---|---|---|---|---|---|
| fraction from CF > 1.9 kHz, quiet | 0.19 | 0.39 | 0.55 | 0.64 | 0.67 | 0.61 |
| fraction from CF > 1.9 kHz, HP noise | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| total in HP noise / quiet | 0.45 | 0.40 | 0.37 | 0.32 | 0.31 | 0.37 |
| CF <= 1.9 kHz kept in HP noise | 0.56 | 0.67 | 0.81 | 0.89 | 0.93 | 0.94 |
| low-SR share, quiet | 0.20 | 0.21 | 0.22 | 0.22 | 0.23 | 0.30 |
| low-SR share, HP noise | 0.41 | 0.48 | 0.54 | 0.59 | 0.63 | 0.67 |

1-kHz tone (same masker)
| L (dB SPL) | 60 | 65 | 70 | 75 | 80 | 85 |
|---|---|---|---|---|---|---|
| fraction from CF > 1.9 kHz, quiet | 0.25 | 0.44 | 0.57 | 0.64 | 0.66 | 0.60 |
| fraction from CF > 1.9 kHz, HP noise | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| total in HP noise / quiet | 0.44 | 0.40 | 0.36 | 0.33 | 0.31 | 0.37 |
| CF <= 1.9 kHz kept in HP noise | 0.59 | 0.72 | 0.85 | 0.91 | 0.93 | 0.94 |
| low-SR share, quiet | 0.20 | 0.21 | 0.22 | 0.22 | 0.24 | 0.31 |
| low-SR share, HP noise | 0.42 | 0.48 | 0.54 | 0.59 | 0.63 | 0.67 |

At 85 dB the HP noise removes 63% of the information (950 Hz: total 0.37 of quiet, so Delta L rises by a
factor of 1.65 at fixed c and T). Almost all of the loss is the CF > 1.9 kHz spread (61% of the quiet
information); 94% of the information at CF <= 1.9 kHz is kept. In HP noise the low-SR group carries 67%.

## 2. Table IV single-group rows (no normalization; c, T_m, kF, kV refitted; A_sat 1.0083)
| Variant | objective | RMS Houtsma / Florentine / Viemeister (dB) | HP / LP penalty at 85 dB (dB) | c T_m | T_m (s) |
|---|---|---|---|---|---|
| both groups (model of record) | 0.152 | 0.13 / 0.52 / 0.32 | 2.4 / 2.7 | 65.0 | 0.095 |
| high-SR only | 0.318 | 0.57 / 0.48 / 0.26 | 4.3 / 4.5 | 108.7 | 0.091 |
| low-SR only (w 0.005) | 0.811 | 0.73 / 1.44 / 0.73 | 0.5 / 0.7 | 525.5 | 0.046 |
Data penalties: HP 6.6, LP 2.2 dB. Florentine slopes: high-SR only -0.34/-0.44/-0.46; low-SR only -0.46/-0.42/-0.42.
For comparison, with normalization (Draft 6): high-SR only 0.434, low-SR only 0.560.

## 3. ID bootstraps (B = 1000, A_sat 1.0083 and w 0.005 unless stated)
(a) c and T_m both free (results/boot_free.json): corr(log c, log T_m) = -0.95.
c 686 (CI 344 to 1445), T_m 0.095 s (0.043 to 0.204), c T_m 65.7 (50.9 to 85.4), kF 0.767 (0.623 to 0.963),
kV 1.174 (0.994 to 1.376). The product is well determined; c and T_m separately are not, which supports fixing T_m.

(b) Bootstrap that reselects the A_sat x w grid point (T_m fixed 0.0948; results/boot_grid.json).
On the full data the grid minimum with T_m fixed is A_sat 1.0083, w 0.0025 (objective 0.149).
| A_sat \ w | 0.0025 | 0.005 | 0.01 |
|---|---|---|---|
| 0.5 | 171 | 19 | 2 |
| 1.0083 | **358** | 125 | 6 |
| 2 | 102 | 201 | 16 |
A_sat 1.0083 is chosen in 49% of resamples, w 0.0025 in 63%; w 0.01 in 2.4%. With grid reselection,
c T_m spans 30 to 177 (it trades against A_sat).

## 4. AM held-out, 400 versus 50 ms (model of record, AM best point c 4, A_int 0.01, sigma_m 0.401)
| fm (Hz) | 20 | 40 | 80 | 160 | 320 | 640 |
|---|---|---|---|---|---|---|
| model, threshold(400) - threshold(50) (dB) | +0.99 | -0.20 | -1.04 | -1.18 | +0.05 | +1.79 |
| data, threshold(400) - threshold(50) (dB) | -5.23 | -6.24 | -6.06 | -6.32 | -6.05 | -4.98 |
The model's 400-vs-50 ms difference ranges from -1.18 to +1.79 dB (about 1 dB better to 1.8 dB worse for the
longer duration); the data improve by 4.98 to 6.32 dB. The review's approximate values (-1.1 to +1.8; 5.0 to 6.4)
are confirmed with these exact values.

## 5. Multiple-looks AM observer with the model-of-record DC noise
The earlier looks run used an older DC-noise parameter set (c 169.4, T_m 0.121, A_sat 2.07, w 0.0106, no r).
Rerun with the model-of-record DC noise (s2_nodn, c 685.7, T_m 0.0948, A_sat 1.0083, w 0.005, r 0.1 added):
| | earlier | model of record |
|---|---|---|
| best c, A_int, sigma_m | 8, 0.01, 1.389 | 8, 0.01, 1.389 |
| training RMS | 3.91 | 3.92 |
| per set (Viemeister, Dau 3/31/314 Hz, Fig. 9) | 5.45 / 3.25 / 5.36 / 1.33 / 2.38 | 5.47 / 3.28 / 5.36 / 1.33 / 2.39 |
| held-out SR / D400 / D50 | 5.30 / 3.63 / 2.90 | 5.28 / 3.63 / 2.90 |
Unaffected (differences 0.03 dB or less).

## 6. Table V on Jepsen's points (results/table5.json)
RMS (dB), present model of record:
| set | all our points | Jepsen's points |
|---|---|---|
| Dau 3-Hz carrier | 3.22 | 3.40 |
| Dau 31-Hz carrier | 3.19 | 3.27 |
| Dau 314-Hz carrier | 1.86 | 1.97 |
| Viemeister (Jepsen: 4 to 250 Hz) | 2.68 | 1.74 |
| combined, root mean of set MSEs | 2.79 | 2.70 |
Jepsen model on the same points: 2.37. The review's 2.60 mixes Viemeister on Jepsen's 4 to 250 Hz points
with all of our Dau points (3, 5, 7, 10 to 100 Hz; Jepsen has no 7 Hz). On exactly Jepsen's points it is 2.70.
(Frozen normalized model: 2.80 and 2.70, the same.)

## 7. Fig. 8 PLT fixes (make_fig8.py, fig8_mechanism.plt, fig8_preview.png)
- Dashes are now drawn explicitly: each 0.09-in dash (0.06-in gap) is a separate solid polyline. PLT restarts its
  dash pattern at each vertex, so lintype 2 on the dense 60-channel curves rendered as dots.
- y labels shortened to "log10 rate" (a, b, d, e) and "log10 fraction" (c, f); groups are named in the caption.
- Caption addition: "Curves below 10^-6 are not shown."

Updated caption: "Fig. 8. Fiber-group rate patterns and intensity information without fiber-group
normalization. Top row, 1-kHz tone; bottom row, 100 to 8000 Hz noise; 500-ms stimuli. (a, d) High-SR group
rate x1; (b, e) low-SR group rate x2 (window means). (c, f) Information per channel, (d ln x/dL)^2 x, as a
fraction of the total over channels and groups; lines without symbols, high-SR group; lines with circles,
low-SR group. Solid lines, 40 dB SPL; dashed lines, 80 dB SPL. Curves below 10^-6 are not shown."

## 8. Ready for STN's choice
### 8a. r refit to ISO 226 (2.4 dB SPL at 1 kHz), A_sat 1.0083, w 0.005 (results/r_iso226.json, r05.json)
| r | 0 | 0.02 | 0.04 | 0.05 | 0.06 | 0.08 | 0.10 |
|---|---|---|---|---|---|---|---|
| per sample: objective | 0.157 | 0.148 | 0.147 | 0.147 | 0.147 | 0.149 | 0.152 |
| per sample: 1-kHz threshold (dB SPL) | -3.4 | 1.0 | 2.0 | **2.35** | 2.6 | 3.1 | 3.5 |
| window mean: objective | 0.159 | 0.147 | 0.144 | 0.143 | 0.143 | 0.143 | 0.144 |
| window mean: 1-kHz threshold | -3.2 | 1.1 | 2.2 | **2.51** | 2.8 | 3.3 | 3.7 |
r = 0.05 meets ISO 226 within 0.1 dB with either read-out. At r 0.05:
- per sample: objective 0.147, RMS 0.13/0.50/0.31, c 551.3, T_m 0.0985, c T_m 54.3, kF 0.762, kV 1.167, HP/LP 2.5/2.9.
- window mean: objective 0.143, RMS 0.12/0.46/0.31, c 420.9, T_m 0.1259, c T_m 53.0, kF 0.744, kV 1.114, HP/LP 2.5/3.0.
- thresholds 125 to 8000 Hz (per sample): 6.2 6.1 3.7 2.4 1.8 1.9 2.1 2.2 2.2; TI slope -12.8 dB/decade.
The objective is flat between r 0.02 and 0.08 and worsens at r = 0 (0.157). This does not reproduce the
review's "r = 0: 0.137". At r = 0 channels without drive have x = 0, which leaves thresholds undefined above
1 kHz (0/0), so r = 0 is not usable in this form. Please check where 0.137 came from.

### 8b. Window-mean read-out, full set
ID fit (r 0.1): objective 0.144 (Draft 7). Thresholds (r 0.1): 7.4 7.3 5.0 3.7 3.2 3.3 3.5 3.6 3.6 dB SPL,
TI slope -13.0.

### 8c. AM fit and held-out with the DC noise of each option (c and T_m from the matching ID fit; r added to dc)
| ID option | best c, A_int, sigma_m | training RMS | Viemeister / Dau 3 / 31 / 314 / Fig. 9 | held-out SR / D400 / D50 |
|---|---|---|---|---|
| per sample, r 0.1 (model of record) | 4, 0.01, 0.401 | 2.70 | 2.68 / 3.22 / 3.19 / 1.86 / 2.32 | 4.16 / 3.47 / 3.48 |
| window mean, r 0.1 | 4, 0.01, 0.401 | 2.70 | 2.68 / 3.21 / 3.19 / 1.86 / 2.32 | 4.16 / 3.47 / 3.48 |
| per sample, r 0.05 | 4, 0.01, 0.401 | 2.70 | 2.68 / 3.21 / 3.18 / 1.86 / 2.32 | 4.17 / 3.48 / 3.47 |
| window mean, r 0.05 | 4, 0.01, 0.401 | 2.70 | 2.68 / 3.21 / 3.18 / 1.86 / 2.32 | 4.17 / 3.48 / 3.47 |
AM results do not depend on either choice (0.01 dB). The DC-noise function (s2_nodn) evaluates x_g at the
window-mean rate in all four rows; only c, T_m and r change.
