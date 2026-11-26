# Disturbance stress test: protocol fixed before the run

Written on 26 November 2026, before any simulation under the conditions below was run.

## Purpose

In the nominal study and in the robustness test, no tuned controller left the prescribed funnel. That includes the controllers that have no funnel (PID+AW, SMC, BS, NFTSMC). The funnel guarantee can only make a difference when something pushes the tracking error toward the boundary.

This test asks:
- whether an external torque disturbance on the links, which is not part of any controller's model, makes the controllers without a funnel leave it;
- whether the proposed controller stays inside its funnel, or inside its widened funnel when the drives saturate (Theorem 3).

## Controllers

These are the same nine runs as in the funnel-width sweep and the robustness test:
- the proposed controller;
- the proposed controller with a fixed funnel;
- PID+AW, SMC, BS, NFTSMC, ET-PPC and MF-PPC;
- the ablation without adaptation.

All use the gains of the nominal tuning (seeds 3001–3010). No gain, threshold, funnel parameter, widening parameter or projection bound is changed for this test.

## Disturbance

The disturbance is added to the existing sinusoidal link disturbance of the main study, d(t) = d_sin(t) + d_p(t).

- **Pulse.** d_p,i(t) = s_i·A for t0 ≤ t < t0 + 0.05 s, and zero otherwise.
- **Load step.** d_p,i(t) = s_i·A for t0 ≤ t < t0 + 1.0 s, and zero otherwise.

Here:
- A [N m] is the amplitude, the same on both joints;
- s_i = ±1 is a random sign, drawn independently for each joint;
- t0 is drawn uniformly from [4, 10] s.

The draws come from a separate random stream (seed + 777). The plant parameters, noise, sinusoidal disturbance and initial state of each trial are therefore identical to the trial without the pulse.

Amplitudes: A ∈ {2.5, 5, 10, 15, 20, 30} N m, for both shapes. This makes 12 conditions.

The grid was chosen without any pilot run. The upper end is half the drive limit u_max = 60 N m, chosen so that the grid covers both disturbances the drives can reject and disturbances they cannot.

## Trials

- 20 trials per condition, with seeds 6001–6020. These seeds are used nowhere else.
- The same seeds and draws are used for all controllers.
- The final funnel width is 0.08 rad, as in the main study.

## Outcomes

For every controller and condition:
1. the number of trials (of 20) in which the error left the prescribed funnel, |e_i| ≥ ρ_i at any sample;
2. the number of trials that diverged, that is, max |e_i| > 1 rad or a non-finite value;
3. the median, over the trials, of the peak normalized error max_t max_i |e_i|/ρ_i;
4. the mean RMSE_sum over the trials that did not diverge;
5. the mean percentage of saturated samples;
6. for the proposed controller, the number of trials in which the error left the widened funnel, |e_i| ≥ ρ_i + η_i, and the largest widening max η_i. Theorem 3 predicts 0 for the first number whenever the drive excess stays bounded. Any violation will be reported.

## Reporting rules

- All conditions, controllers and outcomes above are reported, whatever they show, including the case in which no controller leaves the funnel or all do.
- No condition, trial or outcome is added, removed or changed after the run.
- If a coding error is found after the run, it is fixed and the whole test is rerun, and the fix is recorded at the end of this file.

## Record of changes after the run

(none)
