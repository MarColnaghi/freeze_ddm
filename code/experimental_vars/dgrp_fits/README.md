# DGRP / CS freeze-duration fits (Dec 2026)

Scripts behind the DGRP loom-evoked freeze and baseline immobility duration fits.
Outputs (figures, `.mat` results and cached tables) go to
`figures/experimental_vars/freeze_durations/fd_km_density/DGRP` and `.../CS`.

Main convention: freezes/bouts >= 0.2 s (12 frames), `*_0p2` / `*_from0p2s`.
The scripts without that suffix are the earlier 4-frame versions.
Run with `addpath(genpath('code'))`; each script is a plain script (`run(...)`).

## Order and dependencies

1. **Caches** (build once; later scripts load them)
   - `run_dgrp_km_density.m`: pooled KM density figure; saves `dgrp_freezes_mindur4.mat` (loom freezes).
   - `dgrp_bsl_vs_loom.m`: saves `dgrp_bsl_bouts_mindur4.mat` (baseline bouts, `flies_kept`, `fly_line`).
   - `cs_bsl_fits.m`: saves `CS/cs_bsl_bouts_mindur4_ct70.mat` (CS baseline bouts, contact 70 px).
2. **Descriptive figures**
   - `run_dgrp_by_line.m`: KM density / hazard per line (linear).
   - `dgrp_hazard_overlay.m`: break hazards of all lines overlaid.
   - `dgrp_density_log.m`, `dgrp_density_loglog.m`, `dgrp_density_overlay_loglog.m`: log and log-log densities, loom vs baseline.
   - `dgrp_bsl_vs_loom_from0p2s.m`: baseline vs loom metrics across lines.
3. **Baseline fits** (exponential, power law, Lomax, Weibull, 2-exp mixture; BIC)
   - `dgrp_bsl_fits_0p2.m`, `cs_bsl_fits_0p2.m`.
4. **Loom fits**
   - `dgrp_loom_fits_expIG_0p2.m`: per line, exponential short + inverse-Gaussian long, and a single Lomax. Saves `dgrp_loom_fits_expIG_from0p2s.mat`.
   - `dgrp_loom_fits_expIG_fig_0p2.m`: figure of those separate fits (log-log).
   - `dgrp_shared_long_test_0p2.m`: one IG long component shared across lines, LR tests, 200-sample fly bootstrap (parfor). Saves `dgrp_shared_long_test_from0p2s.mat`. Needs the previous `.mat`. Slow.
   - `dgrp_shared_fig_0p2.m`: per-line shared fit, log-log.
   - `dgrp_shared_fig_linear_0p2.m`: per-line shared fit, linear axes, density and break rate.
   - `dgrp_loom_fits.m`: earlier attempt (baseline Lomax as the short component), superseded.

These were written as scratch scripts and recovered from the session transcript;
paths are absolute (`out_dir` at the top of each).
