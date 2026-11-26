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
| `FJ_PPC_ETC_v2.m` | Complete study: plant, controllers, gain tuning, Monte-Carlo campaign, threshold sweep, funnel-width sweep, statistics and figures. |
| `verify_numbers.m` | Recomputes every number quoted in the manuscript from the saved results. |
| `results/` | Saved results of the published run (`gain_tuning.mat`, `mc_results.mat`, `sweep_results.mat`, `funnel_sweep.mat`) and the text summaries `gain_tuning.txt` and `summary.txt`. |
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

% repeat the tuning of the gains (about seven minutes)
setenv('FIGS_ONLY',''); setenv('GAIN_TUNING','1'); FJ_PPC_ETC_v2

% print every number used in the manuscript
verify_numbers
```

The full study takes about 15 to 20 minutes on a 4-core machine. Results are written to `results/`, and figures to `figures/`.

Optional environment variables:

| Variable | Effect |
|----------|--------|
| `MC_TRIALS`, `SWEEP_TRIALS` | Number of Monte-Carlo trials (default 50) and of trials per sweep point (default 10). |
| `QUICK=1` | Skip the sweeps and the figures. |
| `FIGS_ONLY=1` | Redraw the figures from `results/` without re-running the study. |
| `GAIN_TUNING=1` | Repeat the choice of the bandwidth factors on the 10 tuning trials (`results/gain_tuning.txt`, `figures/fig_gaintuning.png`). |
| `FIGDIR` | Output folder for the figures. |
| `TUNE` | Override parameters, e.g. `TUNE="rhoi=[0.06;0.06]"` for a narrower funnel, or `TUNE="kappa=[1 1 1 1 1 1 1]"` to run every controller with its untuned base gains. Separate several overrides with `\|`. |

## Fair comparison

All controllers share the same drive servo, the same 4 ms actuator lag, the same actuator limit (60 N m) and the same measurement-noise realization in each trial. They differ only in how the central controller computes the link-acceleration command and the spring-torque set-point. The gains of all controllers, the proposed one included, are tuned with the same procedure. The closed-loop bandwidth of each controller is scaled by a factor κ (each gain is multiplied by κⁿ, where n is its order in 1/s), and κ is chosen on 10 tuning trials that are used nowhere else: the factor with the lowest RMSE at which no trial diverged, left the funnel or saturated the actuator. SMC, NFTSMC and ET-PPC saturate the actuator at every factor, so for them the saturation condition is dropped. The chosen factors are stored in `S.kappa` (function `setup`), the resulting gains are printed in `results/summary.txt` and listed in Table 4 of the manuscript, and `GAIN_TUNING=1` repeats the choice. The same gains are used in every trial.

| # | Controller | Set-point transmission | Bandwidth factor κ |
|---|------------|------------------------|-------------------:|
| 1 | Proposed (adaptive PPC backstepping) | event-triggered, decaying threshold | 1 |
| 2 | PID with anti-windup | every sample | 1.68 |
| 3 | Boundary-layer sliding-mode control | every sample | 1.19 |
| 4 | Backstepping | every sample | 1.41 |
| 5 | Non-singular fast terminal SMC | every sample | 0.84 |
| 6 | ET-PPC (conventional PPC backstepping, nominal model) | event-triggered, relative threshold | 2 |
| 7 | Proposed without adaptation (ablation) | event-triggered, decaying threshold | 1 |

The study also runs PID+AW with the trigger of the proposed controller, to separate the effect of the trigger from that of the control law.

## Main results (50 trials, final funnel width 0.08 rad)

| Metric | Proposed | PID+AW | SMC | BS | NFTSMC | ET-PPC |
|--------|---------:|-------:|----:|---:|-------:|-------:|
| RMSE sum (mrad) | 20.7 | 18.8 | 21.5 | 27.0 | 25.9 | **18.4** |
| ITAE (rad s²) | 0.78 | **0.72** | 1.08 | 1.75 | 1.36 | 0.93 |
| Funnel violation (%) | **0** | **0** | **0** | **0** | 0.02 | **0** |
| Saturated samples (%) | **0** | <0.001 | 6.3 | <0.001 | 4.3 | 0.17 |
| Chattering (N m/s) | **2081** | 2131 | 5708 | 2304 | 4593 | 3834 |
| Update rate (%) | **29.3** | 100 | 100 | 100 | 100 | 71.3 |

The update rate is the percentage of sampling instants at which a packet is sent to the drives. `results/summary.txt` lists all metrics with standard deviations and the paired two-sided Wilcoxon signed-rank tests of the proposed controller against each baseline. With tuned gains, ET-PPC and PID+AW have an 11.1 % and 9.4 % lower RMSE than the proposed controller, which is more accurate than SMC, NFTSMC and BS. All five RMSE differences are significant (largest p = 3.5e-7, or 1.8e-6 after a Bonferroni correction for the five comparisons). With the trigger of the proposed controller, PID+AW transmitted at 30.4 % of the sampling instants with an RMSE sum of 19.2 mrad, 7.1 % below the proposed controller. The low update rate is therefore a property of the trigger; what the proposed controller adds is the guarantee, not accuracy. The stiffness guard of the trigger acted rarely: only 0.13 % of the transmissions (about 1 in 750) were caused by the guard alone (`Guard-only [% events]` in the summary).

## Limitations

- Actuator saturation is not compensated. The torque limit is an actuator-feasibility condition of the theory, verified numerically for this example only.
- With all gains tuned by the same procedure, ET-PPC and PID+AW are about 10 % more accurate than the proposed controller, and the proposed trigger reduces the transmissions of PID+AW as much as its own (`figures/fig_tradeoff.png`). The tuning varies one bandwidth factor per controller (`figures/fig_gaintuning.png`).
- In the simulations, narrow funnels led to loss of stability: at a final width of 0.05 rad or less, both prescribed-performance controllers left the funnel in all 40 trials and diverged in most of them, whereas the tuned PID+AW, SMC and BS controllers stayed inside every funnel tested (`figures/fig_funnelsweep.png`; panel (c) shows the share of samples in which the actuator saturated); at 0.06 rad, the proposed controller diverged in 5 of 50 trials (`TUNE="rhoi=[0.06;0.06]"`). This limit is an empirical observation for this example, not a bound derived from the theory.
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
