# Simulating the fitted models in MATLAB

Python fits, MATLAB simulates. A fit is exported once to a `.mat`, and everything here draws from that file, so no
parameter or signal is ever retyped.

## 1. Export the fit (gpu1, in bayes_fpe_fork, when no fit is running)

```bash
JAX_PLATFORMS=cpu python sim/export_trials_for_matlab.py --run-dir <folder with the fit's summary.csv>
```

This writes `matlab_export.mat` in that folder (copy it here by hand, git ignores it), at the posterior means: the signal each trial's accumulator sees, the
per-trial parameters, the censor times, the truncation, the real freeze durations, and two sets of answers for the test.

## 2. Check it (MATLAB, once per exported file)

```matlab
addpath code/sims/fitted_models
test_matlab_vs_python('matlab_export.mat')
```

## 3. Use it

```matlab
S   = load('matlab_export.mat');
rts = sim_tv_dataset(S, 'n_rep', 10, 'seed', 1);        % nTrials x 10 freeze durations, -1 = censored
real = S.real_rts;                                      % the data, same rows
[traj, t] = sim_tv_trial_paths(S, 1, 200, 'seed', 1);   % 200 decision-variable paths of trial 1
```

| File | What it does |
|---|---|
| `sim_tv_dataset.m` | freeze durations of the whole dataset, truncated and censored as in the fit |
| `sim_tv_trial_paths.m` | paths of one trial, for plots; not truncated |
| `tv_first_passage.m` | the integration loop both use; twin of `bayes_fpe_fork/sim/tv_path_simulator.py`, change them together |
| `tv_draw_starts.m`, `tv_trial_params.m` | start spread; reading the parameters |
| `test_matlab_vs_python.m` | the check |

Covered: one- and two-process models, leak, any start (fixed, gap, spread), delays, the short pool, signal transforms and
signal-dependent noise. Not covered: the observation contaminant (the exporter refuses it).

Keep the defaults `exact_ou` + `bridge`. Checking for a crossing only at the end of each step ends freezes late, and at
60 Hz that made the median freeze past 0.5 s about 13% too long for the 0.5 s leak fit, whose start is 0.1 below the bound.

## Without a fit

`simple_model` builds the same struct from parameters you type in, so steps 1 and 2 are not needed:

```matlab
S   = simple_model('bias', 0.8, 'leak', 0.5, 'bound', 1);
rts = sim_tv_dataset(S, 'n_rep', 5000, 'seed', 1);
```

`help simple_model` lists the options: start or gap, start spread, a signal, contact times, truncation, the short pool.
