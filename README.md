# Adaptive Prescribed-Performance Backstepping Control with Event-Triggered Actuation for Flexible-Joint Manipulators

MATLAB code that reproduces every table and figure of the revised manuscript *"Adaptive Prescribed-Performance Backstepping Control with Event-Triggered Actuation for Flexible-Joint Manipulators under Payload Variation"*. It simulates a 2-DOF flexible-joint arm with abrupt payload changes, the proposed controller, five baseline controllers and an ablation, and evaluates them in a 50-trial Monte-Carlo study.

## The controller in brief

The controller is a cascade with two parts:

| Part | Where it runs | What it does |
|------|---------------|--------------|
| Central controller | central computer | Two prescribed-performance backstepping steps compute the spring-torque set-point `tau*` that keeps the tracking error inside a user-defined funnel. |
| Adaptation | central computer | Projection-based laws estimate the payload mass and the two joint stiffnesses (three physical parameters, no function approximators). |
| Event trigger | central computer → drives | The packet `(tau*, a_q, K_hat)` is sent only when `‖tau*_k − tau*‖ ≥ d1 + d2·exp(−d3·t)`, or when the stiffness estimate has drifted by `‖K_hat_k − K_hat‖∞ ≥ dK` (a small guard required by the stability proof; `dK = 1 N m/rad`). |
| Joint-drive servo | each drive, every sample | A second-order command filter and a PD servo realize the spring torque. The servo replaces steps 3–4 of conventional flexible-joint backstepping. |

## Repository contents

| Path | Description |
|------|-------------|
| `FJ_PPC_ETC_v2.m` | Complete study: plant, controllers, Monte-Carlo campaign, threshold sweep, funnel-width sweep, statistics and figures. |
| `verify_numbers.m` | Recomputes every number quoted in the manuscript from the saved results. |
| `results/` | Saved results of the published run (`mc_results.mat`, `sweep_results.mat`, `funnel_sweep.mat`) and the text summary `summary.txt`. |
| `figures/` | The figures as they appear in the manuscript. |

## Requirements

- MATLAB R2021a or newer.
- Statistics and Machine Learning Toolbox (`signrank`, `prctile`).
- Parallel Computing Toolbox (optional). Without it, `parfor` runs serially.

## How to run

```matlab
% full study: 50 Monte-Carlo trials + sweeps + figures
FJ_PPC_ETC_v2

% redraw the figures from the saved results (about one minute)
setenv('FIGS_ONLY','1'); FJ_PPC_ETC_v2

% print every number used in the manuscript
verify_numbers
```

The full study takes about 15 minutes on a 4-core machine. Results are written to `results/`, and figures to `figures/`.

Optional environment variables:

| Variable | Effect |
|----------|--------|
| `MC_TRIALS`, `SWEEP_TRIALS` | Number of Monte-Carlo trials (default 50) and of trials per sweep point (default 10). |
| `QUICK=1` | Skip the sweeps and the figures. |
| `FIGS_ONLY=1` | Redraw the figures from `results/` without re-running the study. |
| `FIGDIR` | Output folder for the figures. |
| `TUNE` | Override parameters, e.g. `TUNE="rhoi=[0.06;0.06]"` for a narrower funnel. Separate several overrides with `\|`. |

## Fair comparison

All controllers share the same drive servo, the same 4 ms actuator lag, the same actuator limit (60 N m) and the same measurement-noise realization in each trial. They differ only in how the central controller computes the link-acceleration command and the spring-torque set-point. The baseline laws and gains are listed in `FJ_PPC_ETC_v2.m` (function `sim_ctrl`) and in Table 4 of the manuscript. They were not re-tuned for the revision, and the same gains are used in every trial.

| # | Controller | Set-point transmission |
|---|------------|------------------------|
| 1 | Proposed (adaptive PPC backstepping) | event-triggered, decaying threshold |
| 2 | PID with anti-windup | every sample |
| 3 | Boundary-layer sliding-mode control | every sample |
| 4 | Backstepping | every sample |
| 5 | Non-singular fast terminal SMC | every sample |
| 6 | ET-PPC (conventional PPC backstepping, nominal model) | event-triggered, relative threshold |
| 7 | Proposed without adaptation (ablation) | event-triggered, decaying threshold |

## Main results (50 trials, final funnel width 0.08 rad)

| Metric | Proposed | PID+AW | SMC | BS | NFTSMC | ET-PPC |
|--------|---------:|-------:|----:|---:|-------:|-------:|
| RMSE sum (mrad) | **20.7** | 42.6 | 48.6 | 47.1 | 28.5 | 27.4 |
| ITAE (rad s²) | **0.78** | 2.54 | 2.80 | 3.44 | 1.61 | 1.61 |
| Funnel violation (%) | **0** | **0** | 4.8 | **0** | **0** | **0** |
| Chattering (N m/s) | 2081 | **867** | 4688 | 1240 | 4676 | 2250 |
| Update rate (%) | **29.3** | 100 | 100 | 100 | 100 | 48.1 |

The update rate is the percentage of sampling instants at which a packet is sent to the drives. `results/summary.txt` lists all metrics with standard deviations and the paired two-sided Wilcoxon signed-rank tests of the proposed controller against each baseline. For the RMSE, all five p-values are at most 2.2e-9, and below 1.2e-8 after a Bonferroni correction for the five comparisons. The stiffness guard of the trigger acted rarely: only 0.13 % of the transmissions (about 1 in 750) were caused by the guard alone (`Guard-only [% events]` in the summary).

## Limitations

- Actuator saturation is not compensated. The torque limit is an actuator-feasibility condition of the theory, verified numerically for this example only.
- In the simulations, narrow funnels led to loss of stability: at a final width of 0.05 rad or less, both prescribed-performance controllers diverged in most trials (`figures/fig_funnelsweep.png`; panel (c) shows the share of samples in which the actuator saturated); at 0.06 rad, the proposed controller diverged in 5 of 50 trials (`TUNE="rhoi=[0.06;0.06]"`). This limit is an empirical observation for this example, not a bound derived from the theory.
- The payload and stiffness estimates are bounded but do not, in general, converge to the true values, because the reference is not persistently exciting.

## Reproducibility

Every trial uses a fixed random seed, and all controllers in a trial see the same noise. Repeated runs on the same MATLAB release give identical results.

## Previous version

The code that accompanied the first submission is available under the tag [`v1-initial-submission`](../../tree/v1-initial-submission). It implements the earlier design, including its anti-windup state and its earlier payload adaptation law; both were changed in the revision, and only the code on the main branch matches the revised manuscript.

## Citation

The manuscript is under review. Please cite it as follows until the final reference is available:

```bibtex
@article{sadman_ppcbset_flexiblejoint,
  author  = {Raheeb Sadman},
  title   = {Adaptive Prescribed-Performance Backstepping Control with
             Event-Triggered Actuation for Flexible-Joint Manipulators
             under Payload Variation},
  journal = {Manuscript under review},
  year    = {2026},
  note    = {Code: https://github.com/Raheeb223/ppc-bs-et-flexible-joint}
}
```

## License

Released under the MIT License. See [`LICENSE`](LICENSE).
