# Adaptive Prescribed-Performance Backstepping Control with Event-Triggered Actuation for Flexible-Joint Manipulators

MATLAB code that reproduces every table and figure of the revised manuscript *"Adaptive Prescribed-Performance Backstepping Control with Event-Triggered Actuation for Flexible-Joint Manipulators under Payload Variation"*. It simulates a 2-DOF flexible-joint arm with abrupt payload changes, the proposed controller, six baseline controllers and an ablation, and evaluates them in a 50-trial Monte-Carlo study, a funnel-width sweep, a comparison of the predicted and the observed narrowest funnel, and a robustness test fixed in advance.

## The controller in brief

The controller is a cascade with two parts:

| Part | Where it runs | What it does |
|------|---------------|--------------|
| Central controller | central computer | Two prescribed-performance backstepping steps compute the spring-torque set-point `tau*` that keeps the tracking error inside a user-defined funnel. |
| Adaptation | central computer | Projection-based laws estimate the payload mass and the two joint stiffnesses (three physical parameters, no function approximators). |
| Event trigger | central computer → drives | The packet `(tau*, a_q, K_hat)` is sent only when `‖tau*_k − tau*‖ ≥ d1 + d2·exp(−d3·t)`, or when the stiffness estimate has drifted by `‖K_hat_k − K_hat‖∞ ≥ dK` (a small guard required by the stability proof; `dK = 1 N m/rad`). |
| Joint-drive servo | each drive, every sample | A second-order command filter and a PD servo realize the spring torque. The servo replaces steps 3–4 of conventional flexible-joint backstepping. |
| Widening funnel | central computer | When a drive saturates, it reports its torque excess, and the funnel of that joint widens (at most to twice its final width); it shrinks back once the saturation ends. Without saturation, it is exactly inactive. |

## Repository contents

| Path | Description |
|------|-------------|
| `FJ_PPC_ETC_v2.m` | Complete study: plant, controllers, gain tuning, Monte-Carlo campaign, threshold sweep, funnel-width sweep, narrowest-funnel studies, robustness test, disturbance test, long-horizon saturation test, design table of the narrowest funnel, sensitivity and implementation-effects tests, statistics and figures. |
| `verify_numbers.m` | Recomputes every number quoted in the manuscript from the saved results. |
| `results/` | Saved results of the published run (`gain_tuning.mat`, `mc_results.mat`, `sweep_results.mat`, `funnel_sweep.mat`, `critical_width.mat`, `robust_results.mat`) and the text summaries `gain_tuning.txt`, `summary.txt`, `critical_width.txt` and `robust.txt`; results of the later tests (`dist_results.mat`, `critical_width2.mat`, `longsat.mat`) with the summaries `dist.txt`, `critical_width2_pred.txt`, `critical_width2.txt` and `longsat.txt`; the design table (`design_table.txt`), the paired effect sizes (`paired_effects.txt`) and the sensitivity and implementation-effects tests (`sensitivity.mat`, `fidelity.mat`, `sensitivity.txt`, `fidelity.txt`). |
| `results/*_protocol.md` | Protocols of the robustness test, the disturbance test, the refined narrowest-funnel study, the long-horizon saturation test and the sensitivity and implementation-effects tests, each written before the test was run. |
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

% repeat the tuning of the gains (about 25 minutes)
setenv('FIGS_ONLY',''); setenv('GAIN_TUNING','1'); FJ_PPC_ETC_v2

% narrowest funnel: linearization vs. simulation (about 10 minutes)
setenv('GAIN_TUNING',''); setenv('CRITW','1'); FJ_PPC_ETC_v2

% robustness test fixed in advance (about 25 minutes)
setenv('CRITW',''); setenv('ROBUST','1'); FJ_PPC_ETC_v2

% disturbance test fixed in advance (about 80 minutes)
setenv('ROBUST',''); setenv('DIST','1'); FJ_PPC_ETC_v2

% refined narrowest funnel: predictions first, then the width grid (about 60 minutes)
setenv('DIST',''); setenv('CRITW2','pred'); FJ_PPC_ETC_v2
setenv('CRITW2','grid'); FJ_PPC_ETC_v2

% long-horizon saturation test, 60 s runs (about 30 minutes)
setenv('CRITW2',''); setenv('LONGSAT','1'); FJ_PPC_ETC_v2

% narrowest funnel for other drives, and paired effect sizes (about one minute)
setenv('LONGSAT',''); setenv('DESIGN','1'); FJ_PPC_ETC_v2

% sensitivity to k_p and delta_1 (about 25 minutes), then network delay and quantization (about 60 minutes)
setenv('DESIGN',''); setenv('SENS','1'); FJ_PPC_ETC_v2
setenv('SENS',''); setenv('FIDEL','1'); FJ_PPC_ETC_v2

% narrowest funnel with the measurement model; MF-PPC under the conditions of its paper;
% servo P-term on the filtered deflection (a few minutes each)
setenv('FIDEL',''); setenv('CRITW3','1'); FJ_PPC_ETC_v2
setenv('CRITW3',''); setenv('MFORIG','1'); FJ_PPC_ETC_v2
setenv('MFORIG',''); setenv('SERVOPF','1'); FJ_PPC_ETC_v2

% print every number used in the manuscript
verify_numbers
```

The full study takes about 30 minutes on a 4-core machine. Results are written to `results/`, and figures to `figures/`.

Optional environment variables:

| Variable | Effect |
|----------|--------|
| `MC_TRIALS`, `SWEEP_TRIALS` | Number of Monte-Carlo trials (default 50) and of trials per sweep point (default 10). |
| `QUICK=1` | Skip the sweeps and the figures. |
| `FIGS_ONLY=1` | Redraw the figures from `results/` without re-running the study. |
| `GAIN_TUNING=1` | Repeat the choice of the bandwidth factors on the 10 tuning trials (`results/gain_tuning.txt`, `figures/fig_gaintuning.png`). |
| `CRITW=1` | Compare the narrowest funnel predicted by the linearization with simulations (`results/critical_width.txt`, `figures/fig_critwidth.png`). |
| `ROBUST=1` | Run the robustness test of `results/robustness_protocol.md` (`results/robust.txt`). |
| `DIST=1` | Run the disturbance test of `results/disturbance_protocol.md` (`results/dist.txt`). |
| `CRITW2=pred`, `CRITW2=grid` | Refined narrowest funnel of `results/critical_width2_protocol.md`: predictions, then simulations on the width grid (`results/critical_width2.txt`, `figures/fig_critwidth.png`). |
| `LONGSAT=1` | Run the long-horizon saturation test of `results/longsat_protocol.md` (`results/longsat.txt`). |
| `DESIGN=1` | Compute the predicted narrowest funnel for drives with other servo gains, command filters and actuator lags (`results/design_table.txt`), and the paired effect sizes of the main study (`results/paired_effects.txt`). No simulation. |
| `SENS=1` | Sensitivity of the proposed controller to `k_p` and `delta_1` (`results/sensitivity_fidelity_protocol.md`, `results/sensitivity.txt`). |
| `FIDEL=1` | All controllers with a network delay of 2 or 5 ms, 16-bit encoders and a 12-bit torque command (same protocol, `results/fidelity.txt`). |
| `CRITW3=1` | Narrowest funnel predicted with the velocity filter and the hold delay of the simulation added to the linearization (`results/critical_width3.txt`). No simulation. |
| `MFORIG=1` | MF-PPC with an ideal actuator, a start at rest, and without noise and disturbance (`results/mf_original.txt`). |
| `SERVOPF=1` | Drive servo with its P-term on the filtered deflection instead of the held set-point (`results/servo_pf.txt`). |
| `FIGDIR` | Output folder for the figures. |
| `TUNE` | Override parameters, e.g. `TUNE="rhoi=[0.06;0.06]"` for a narrower funnel, or `TUNE="kappa=[1 1 1 1 1 1 1 1]"` to run every controller with its untuned base gains. Separate several overrides with `\|`. |

## Fair comparison

All controllers share the same drive servo, the same 4 ms actuator lag, the same actuator limit (60 N m) and the same measurement-noise realization in each trial. They differ only in how the central controller computes the link-acceleration command and the spring-torque set-point. The gains of all controllers, the proposed one included, are tuned with the same procedure. The closed-loop bandwidth of each controller is scaled by a factor χ (each gain is multiplied by χⁿ, where n is its order in 1/s), and χ is chosen on 10 tuning trials that are used nowhere else: the factor with the lowest RMSE at which no trial diverged, left the funnel or saturated the actuator. SMC, NFTSMC and ET-PPC saturate the actuator at every factor, so for them the saturation condition is dropped. Without the saturation condition for all controllers, the proposed controller would take χ = 1.19 (18.5 mrad on the tuning trials) and PID+AW χ = 2 (16.3 mrad); PID+AW is the most accurate under both rules (`results/gain_tuning.txt`). The chosen factors are stored in `S.kappa` (function `setup`), the resulting gains are printed in `results/summary.txt` and listed in Table 5 of the manuscript, and `GAIN_TUNING=1` repeats the choice. The same gains are used in every trial.

| # | Controller | Set-point transmission | Bandwidth factor χ |
|---|------------|------------------------|-------------------:|
| 1 | Proposed (adaptive PPC backstepping) | event-triggered, decaying threshold | 1 |
| 2 | PID with anti-windup | every sample | 1.68 |
| 3 | Boundary-layer sliding-mode control | every sample | 1.19 |
| 4 | Backstepping | every sample | 1.41 |
| 5 | Non-singular fast terminal SMC | every sample | 0.84 |
| 6 | ET-PPC (conventional PPC backstepping, nominal model) | event-triggered, relative threshold | 2 |
| 7 | Proposed without adaptation (ablation) | event-triggered, decaying threshold | 1 |
| 8 | Model-free PPC (Psomopoulou et al., IEEE TCST 2015), link side, with the shared drive servo | every sample | no admissible factor |

The study also runs PID+AW with the trigger of the proposed controller, to separate the effect of the trigger from that of the control law. The model-free PPC was tuned on a two-dimensional grid of 117 settings (factors up to 32 and 8 for its two levels); none avoided divergence on the tuning trials, so it keeps its base gains.

## Main results (50 trials, final funnel width 0.08 rad)

| Metric | Proposed | PID+AW | SMC | BS | NFTSMC | ET-PPC |
|--------|---------:|-------:|----:|---:|-------:|-------:|
| RMSE sum (mrad) | 20.7 | 18.8 | 21.5 | 27.0 | 25.9 | **18.4** |
| ITAE (rad s²) | 0.78 | **0.72** | 1.08 | 1.75 | 1.36 | 0.93 |
| Funnel violation (%) | **0** | **0** | **0** | **0** | 0.02 | **0** |
| Saturated samples (%) | **0** | <0.001 | 6.3 | <0.001 | 4.3 | 0.17 |
| Chattering (N m/s) | **2081** | 2131 | 5708 | 2304 | 4593 | 3834 |
| Update rate (%) | **29.3** | 100 | 100 | 100 | 100 | 71.3 |

The update rate is the percentage of sampling instants at which a packet is sent to the drives. `results/summary.txt` lists all metrics with standard deviations and the paired two-sided Wilcoxon signed-rank tests of the proposed controller against each baseline. With tuned gains, ET-PPC and PID+AW have an 11.1 % and 9.4 % lower RMSE than the proposed controller, which is more accurate than SMC, NFTSMC and BS. All five RMSE differences are significant (largest p = 3.5e-7, or 1.8e-6 after a Bonferroni correction for the five comparisons). With the trigger of the proposed controller, PID+AW transmitted at 30.4 % of the sampling instants with an RMSE sum of 19.2 mrad, 7.1 % below the proposed controller. The low update rate is therefore a property of the trigger. The model-free PPC is not in the table: it left the funnel in all 50 trials, with errors above 0.7 rad in every trial. With the widening funnel, the proposed controller is identical to the version with a fixed funnel in this study, because no drive saturated. The stiffness guard of the trigger acted rarely: only 0.13 % of the transmissions (about 1 in 750) were caused by the guard alone (`Guard-only [% events]` in the summary).

## Limits of the guarantee

- **Narrowest funnel.** A linearization of the closed loop gives a lower bound on the funnel width, `rho_c = sqrt(lambda/s_c)`, where `lambda` is the funnel gain and `s_c` the largest funnel stiffness that the drive tolerates (77 N m/rad here, so `rho_c` = 0.051 rad). In nine configurations, two of them predicted before they were simulated (a third, `Lambda` doubled, follows from the `sqrt(lambda)` scaling), every trial with a fixed funnel left it below the predicted width, and the observed limits lay 2–25 % above it (`figures/fig_critwidth.png`). A refinement that accounts for the nonlinearity of the funnel closed only a small part of this gap and failed the criterion fixed in advance (`results/critical_width2.txt`). Adding the velocity filter and the hold delay of the simulation to the linearization changed the predictions by at most 5 % and did not remove the one-sided gap (`results/critical_width3.txt`). Without any torque limit, the controller failed at the same widths: the limit is set by the dynamics of the drive, not by its torque limit.
- **Design table.** `DESIGN=1` computes `rho_c` before any experiment for other drives (`results/design_table.txt`). A faster command filter lowers it most (0.045 rad at 120 rad/s); beyond `k_p` of about 400 s^-2 a faster servo hardly helps; a drive with `k_p` <= 225 s^-2 and a 30 rad/s filter is unstable at every width with these gains.
- **Saturation.** No anti-windup compensator is added. Under saturation with a finite excess, the guarantee is kept within the widening funnel. In the funnel-width sweep, the widening funnel kept the controller inside the prescribed funnel down to 0.05 rad, where the fixed funnel lost stability in 9 of 10 trials, and kept 9 of 10 trials stable at 0.04 rad. It never acts when no drive saturates (as in the main study), and with gains that are too low it can be harmful. Below the critical width, the linearized loop cannot recover the prescribed funnel robustly, and in runs of 60 s at 0.040 and 0.045 rad, the drives saturated again and again, and the error left the prescribed funnel in 19 of 20 trials (`results/longsat.txt`).
- **Robustness test.** In a robustness test fixed in advance (`results/robustness_protocol.md`), with the payload x1.5 or x2, the stiffness -20 % or +20 %, or the reference 1.25 or 1.5 times faster, the proposed controller never left the funnel in 120 trials, even with the payload and the stiffness outside its projection sets. PID+AW, BS and ET-PPC did not leave it either and remained as accurate or more accurate; SMC, NFTSMC and the controller without adaptation failed under the payload changes (`results/robust.txt`).
- **Disturbance test.** In a second test fixed in advance (`results/disturbance_protocol.md`), torque pulses and load steps of 2.5–30 N m on the links pushed the error toward the funnel boundary. From 5 N m on, these disturbances exceed the disturbance bound assumed by Theorem 1, so the test concerns the funnel feedback with the widening funnel, not the theorem. Under load steps of 10 and 15 N m, the proposed controller left the funnel in 3 and 11 of 20 trials, against 8 and 19 for PID+AW, 12 and 20 for BS and 6 and 8 for ET-PPC (exact paired McNemar test against PID+AW: p = 0.06 and 0.008, `results/dist_mcnemar.txt`). From 15 N m on, it lost stability in some trials (6 of 20 under the 15 N m step), and under 20 N m and more in most, whereas PID+AW and BS never lost stability and degraded gradually (`results/dist.txt`).
- **Sensitivity and implementation effects.** In a third test fixed in advance (`results/sensitivity_fidelity_protocol.md`), the proposed controller never left the funnel with `k_p` from 225 to 1600 s^-2, and its RMSE changed by less than 1 mrad. Raising `delta_1` to 4.0 N m lowered the update rate to 3.6 %, but 2 of 50 trials then left the funnel, which missed the prediction. With a network delay of 2 or 5 ms, 16-bit encoders and a 12-bit torque command, it never left the funnel; at 5 ms, ET-PPC lost stability in 9 of 50 trials (`results/sensitivity.txt`, `results/fidelity.txt`).

## Limitations

- Theorem 1 is an existence result. Its explicit gain thresholds are far above the gains used here (for example `k_p* >= 4.4e4` against 400), and its level bound grows with every payload switch, so for the gains of this study the funnel is verified numerically in every trial, not certified.
- The model-free PPC was adapted to the shared set-point drive. It also lost stability with an ideal actuator, a start at rest and no noise or disturbance (`results/mf_original.txt`); it was not reproduced with its own motor-side laws.
- The predicted narrowest funnel is a necessary condition only. Theorem 3 assumes that the saturation excess is finite (or, by Corollary 1, that the saturated time is short); that the widening funnel ensures this above the critical width is shown numerically, and with gains that are too low, the widening funnel can be harmful.
- Disturbances that exceed what the drives can reject make the proposed controller lose stability, whereas the tuned PID+AW and BS controllers degrade gradually.
- With all gains tuned by the same procedure, ET-PPC and PID+AW are about 10 % more accurate than the proposed controller, and the proposed trigger reduces the transmissions of PID+AW as much as its own (`figures/fig_tradeoff.png`). The tuning varies one bandwidth factor per controller (`figures/fig_gaintuning.png`).
- With a fixed funnel, at a final width of 0.05 rad or less, both prescribed-performance controllers left the funnel in all 40 trials of the funnel-width sweep, whereas the tuned PID+AW, SMC and BS controllers stayed inside every funnel tested (`figures/fig_funnelsweep.png`).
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
