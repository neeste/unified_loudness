# Model of record (2026-12-04)

Intensity discrimination in the model of record uses two fiber groups without divisive normalization.
For each channel and sample, u = max(l, 0) + r with r = 0.1 fixed. The low-threshold group saturates,
x1 = u/(1 + u/u_sat) with u_sat = 1.0083, and the high-threshold group is linear, x2 = beta*u with
beta = 0.005. The read-out is the time average y = <x>_t, and counts are Poisson with mean
nu*T_eff*y, where T_eff = T*T_m/(T + T_m), T_m = 0.095 s and nu*T_m = 65.0.

In the code, u_sat is `Asat`, beta is `w`, and nu is `c`.

- `draft7/`: refit without normalization (Draft 7). `RESULTS.md` lists the numbers used in the paper.
- `draft8/`: per-sample read-out with r fixed at 0.1, the checks of r, the AM held-out tests, and Fig. 8.
  `RESULTS.md` lists the numbers used in Draft 8.

These scripts expect the model code in `model/` and the paths set by `scripts/ul_setup_paths.m`.
