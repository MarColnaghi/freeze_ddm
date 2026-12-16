# social_motion

How the motion of the other flies relates to when a fly freezes and when it stops.

| folder | what is in it |
|---|---|
| `helpers` | what every script here uses: `load_sm_freezes`, `sm_paths`, `export_all`, `build_freeze_survival` |
| `event_locked` | social motion, and its parts (summed speed and angle), aligned to the loom, the freeze onset or the break. `sta` is the break-triggered average |
| `sm_vs_freeze` | one value of social motion per freeze against its latency, and before against during |
| `clustering_pipeline` | `clustering_sm_timeseries` sorts the freezes by where their social motion peaks |
| `hazard_kernel` | the kernel that turns recent social motion into the probability of ending a freeze, with its own README |
| `visual_aid` | example traces for explaining the analyses |
| `old` | superseded scripts, kept as they were, see below |

Durations and survival against social motion are not here, they are in
`code/experimental_vars` (`fd_distr_withparam`, `km_by_sm`).

## How a script starts

```matlab
dataset = 'CS';      % 'CS' or 'LC11'
[freezes, paths] = load_sm_freezes('folder', 'event_locked', 'dataset', dataset);
...
export_all(fh, paths, 'name_of_the_figure')
```

- **Selection.** `load_sm_freezes` is a thin layer over `loom_evoked/loom_evoked_freezes`:
  onset in the loom-evoked window, at least 30 frames, looms 2 to 20, without the flies
  that freeze a lot at baseline or the looms that found the fly already frozen.
- **Durations** are the observed ones. A freeze is cut at the first contact (70) and at
  the end of the loom cycle (630 frames), `is_censored` says which, and `duration_raw` is
  the whole freeze. Do not call `impose_contact_threshold` on the table again.
- **Figures** go to `figures/social_motion/<folder>/<dataset>` as pdf, png and svg through
  `exporter`, and fits to `model_results/social_motion/<folder>/<dataset>`. Nothing is
  written next to the code.
- **Datasets.** LC11 has no summed speed, summed angle or pixel-change cache, so
  `signal_profiles_at_break`, `signals_aligned_2_offset`, `sa_ss_sm_timeseries` and
  `socialmotion_timeseries_different_conditions` run on CS only.

Scripts that differ from the default selection on purpose: `signal_profiles_at_break` takes
freezes of at least 150 frames. `signal_profiles_at_break`, `signals_aligned_2_offset`,
`clustering_sm_timeseries` and the generators in `hazard_kernel/recovery` do not cut at
contacts (`contact_threshold` is 0).

## old

They still select freezes and export figures the old way.

| script | use instead |
|---|---|
| `check_fd_distribution` | `experimental_vars/fd_distr_withparam` |
| `freeze_duration_vs_sm` | `experimental_vars/fd_distr_withparam`, `experimental_vars/km_by_sm` |
| `extract_min_distance_from_bouts` | `extract_sm_from_bouts(..., 'cache', 'mindist_cache')` |
| `plot_fits_clusters` | nothing yet: it needs `model_results/fitting_freezes/le_new/dddim2/run03_260407`, whose rows follow the older selection |
