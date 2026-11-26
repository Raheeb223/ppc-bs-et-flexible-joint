# Robustness test: protocol fixed before the run

Written on 26 November 2026, before any simulation under the conditions below was run.

## Purpose

The question is whether the guarantee and the adaptation of the proposed controller give a practical benefit when the operating conditions differ from those used to tune the gains.

## Controllers

The test uses all controllers of the final study, with the gains chosen by the tuning procedure on the nominal scenario (seeds 3001–3010):
- the proposed controller, with the saturation-aware funnel;
- the proposed controller without the saturation-aware funnel;
- PID+AW, SMC, BS, NFTSMC and ET-PPC;
- the model-free PPC baseline;
- the ablation without adaptation.

For this test, no gain, threshold, funnel parameter or projection bound is changed. The saturation-aware funnel has no tuned parameters: its auxiliary system uses the poles of the nominal closed loop. It was designed before this test and is not tuned on the seeds below.

## Conditions

Each condition changes one thing relative to the nominal scenario of the main study.

| Condition | Change | Note |
|---|---|---|
| Payload ×1.5 | All payload masses multiplied by 1.5 (1.2, 2.25 and 1.65 kg before the random factor of ±12%) | The upper bound of the payload projection, 2 kg, is not changed. In part of the run, the true payload lies outside it, so condition (C2) is violated. |
| Payload ×2 | All payload masses multiplied by 2 (1.6, 3.0 and 2.2 kg before the random factor) | As above. |
| Stiffness −20% | True stiffnesses multiplied by 0.8, before the random factor of ±8% | The projection box [0.9, 1.1]·K0 and the nominal stiffness used by the baselines are not changed, so (C2) is violated. |
| Stiffness +20% | True stiffnesses multiplied by 1.2, before the random factor | As above. |
| Faster motion ×1.25 | Frequencies of the reference sinusoids multiplied by 1.25 | Velocities and accelerations are scaled accordingly. The start-up blend is unchanged. |
| Faster motion ×1.5 | Frequencies multiplied by 1.5 | As above. |

**Trials.**
- 20 trials per condition, with seeds 4001–4020. These seeds are used nowhere else.
- The same seeds are used for all controllers and conditions.
- The final funnel width is 0.08 rad, as in the main study.

## Outcomes

For every controller and condition, the following are reported:
1. the number of trials (of 20) in which the error left the prescribed funnel, that is, |e_i| ≥ ρ_i at any sample;
2. the number of trials that diverged, that is, max |e_i| > 1 rad or a non-finite value;
3. the mean RMSE_sum over the trials that did not diverge;
4. the mean percentage of saturated samples;
5. the update rate, for the event-triggered controllers;
6. for the controller with the saturation-aware funnel, the largest widening max|χ_i|, and the number of trials in which the error left the widened funnel. If the conditions of the theorem hold, the second number must be 0; any violation will be reported.

## Reporting rules

- All conditions, controllers and outcomes above are reported, whatever they show.
- No condition, trial or outcome is added, removed or changed after the run.
- If a coding error is found after the run, it is fixed and the whole test is rerun, and the fix is recorded at the end of this file.

## Record of changes after the run

- **26 November 2026.** The first run stopped after the first condition with a coding error. The aggregation of the results failed for a controller whose 20 trials had all diverged (the maximum widening over an empty set of trials). The simulations themselves were not affected. The aggregation was fixed, and the whole test was rerun from the start, with no other change.

## Record of changes before the run

- **26 November 2026, before any run of this test.** The widening funnel was redesigned.
  - The design described under "Controllers" (an auxiliary system with the poles of the nominal closed loop) was unstable when the drives saturated heavily. This showed up in a preliminary check on the tuning seeds 3001–3010.
  - It was replaced by the widening funnel of the manuscript: η' = −a(1 − ξ²)η + b·s, where s is the torque excess of the drive and η is at most ρ∞.
  - Its parameters, a = 0.1 1/s and b = 0.3 rad/(N m s), were chosen on the tuning seeds 3001–3010 at ρ∞ = 0.04–0.06 rad, not on the seeds of this test.
  - No condition, seed, controller or outcome of this protocol was changed. Outcome 6 now refers to the widening η.
