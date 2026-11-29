# Three-link arm: protocol fixed before the run

Written on 29 November 2026, before any three-link simulation was run.

## Purpose

The design and the proofs are written for n links, but the study so far covers only a two-link arm. This test repeats the main steps of the study on a planar three-link arm:
- the prediction of the narrowest funnel;
- the tuning of all controllers with the same protocol;
- the Monte-Carlo comparison;
- the check of the predicted width against simulation.

The code is `FJ3_PPC.m`. It contains a general planar n-link model; with n = 2, it must reproduce the two-link model of `FJ_PPC_ETC_v2.m` to rounding error.

## Plant

Joints 1 and 2 are those of the two-link study. Joint 3 is new.

| Parameter | Joint 1 | Joint 2 | Joint 3 |
|---|---|---|---|
| Link mass (kg) | 1.5 | 1.2 | 0.6 |
| Length (m) | 0.50 | 0.44 | 0.30 |
| Centre of mass (m) | 0.25 | 0.22 | 0.15 |
| Inertia (kg m²) | 0.12 | 0.10 | 0.03 |
| Stiffness (N m/rad) | 300 | 280 | 200 |
| Link damping (N m s/rad) | 0.80 | 0.70 | 0.50 |
| Motor inertia (kg m²) | 0.50 | 0.40 | 0.25 |
| Motor damping (N m s/rad) | 0.50 | 0.40 | 0.30 |

- The arm moves in the vertical plane, as before.
- The payload is a point mass at the centre of mass of link 3. Its schedule is that of the main study: 0, 0.8, 1.5 and 1.1 kg, with steps at 3, 7 and 10 s.
- Reference for joints 1 and 2: as in the main study.
- Reference for joint 3: 0.4 sin(1.3 t) + 0.2 cos(2.1 t), with the same start-up blend.
- Uncertainty, noise, sinusoidal disturbance, drive servo, actuator lag (4 ms), torque limit (60 N m) and sampling (1 ms) are as in the main study. The uncertainty ranges and the third joint's damping are drawn in the same way as the other joints.

## Controllers

- The proposed controller (with the widening funnel), PID+AW, BS and ET-PPC.
- These are the four most accurate controllers of the two-link study, apart from the ablation, and the ones without systematic saturation. SMC and NFTSMC saturated at every bandwidth factor there.
- Base gains: those of the two-link study, with the joint-2 values repeated for joint 3.

## Stages

1. **`STAGE=pred0`.** Narrowest funnel ρ*_∞ predicted for the proposed controller with its base gains. It uses the same computation as Proposition 1 in the main study, over a 9 × 9 grid of q_2 and q_3 in [−0.8, 0.8] rad and the four payload phases.
   - The final funnel width of the three-link study is set by design rule (1): ρ_∞ = max(0.08, 1.4 ρ*_∞), rounded up to a multiple of 5 mrad.
2. **`STAGE=tune`.** Each controller is tuned as in the main study:
   - bandwidth factors χ = 2^−1, 2^−0.75, …, 2^1.5;
   - tuning trials with seeds 3001–3010;
   - the lowest mean RMSE_sum among the factors for which no trial diverged, left the funnel or saturated the actuator;
   - if no factor is admissible, the saturation condition is dropped; if still none is admissible, the controller keeps χ = 1 and this is reported.
3. **`STAGE=pred`.** ρ*_∞ predicted again with the tuned gains of the proposed controller, and written to `three_link_pred.txt` before stage 5.
4. **`STAGE=mc`.** 50 Monte-Carlo trials, seeds 1–50, all four controllers, at the width ρ_∞ of stage 1.
5. **`STAGE=grid`.** Proposed controller with a fixed funnel.
   - Final widths from 0.5 ρ*_∞ to 2 ρ*_∞ (ρ*_∞ of stage 3), rounded to 5 mrad, in steps of 5 mrad.
   - 10 trials per width, seeds 5001–5010.

## Outcomes

- **Stage 1:** ρ*_∞ and the chosen ρ_∞.
- **Stage 2:** the chosen factors and their tuning RMSE.
- **Stage 4:** for each controller:
  - trials that left the funnel;
  - trials that lost stability;
  - mean and standard deviation of RMSE_sum and of the funnel margin max |e_i|/ρ_i;
  - saturated samples;
  - update rate.

  Also stage 4: paired two-sided Wilcoxon signed-rank tests of RMSE_sum, proposed against each baseline.
- **Stage 5:** trials that left the funnel at each width, and the criteria of `critical_width4_protocol.md`:
  - (a) all trials leave the funnel at every width below ρ*_∞;
  - (b) no trial leaves it at 1.4 ρ*_∞ or wider.

## Reporting rules

- All stages, controllers and outcomes are reported, whatever they show.
- No parameter, condition, trial, outcome or criterion is changed after a stage has been run.
