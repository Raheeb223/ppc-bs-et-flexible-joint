# Fallback switch: protocol fixed before the run

Written on 29 November 2026, before any simulation of the switched controller was run.

## Purpose

In the disturbance stress test (`disturbance_protocol.md`, results in `dist.txt`), the proposed controller lost stability under large disturbances, whereas PID+AW and BS never did. The paper suggests the widening funnel reaching its bound as a switching signal to a conventional controller, but this has not been tested. This test asks whether a switch on that signal avoids the loss of stability, and what it costs in the conditions where the proposed controller kept the funnel.

## Switched controller ("Proposed + fallback")

- It runs the proposed controller, with its gains, trigger, adaptation and widening funnel unchanged.
- At the first sample at which the widening of any joint reaches its bound, η_i = ψ̄_i = ρ_∞,i (the cap `aw_cap*rho_inf` of the code), it switches permanently to PID+AW.
- PID+AW uses its own tuned gains (bandwidth factor 2^0.75) and transmits at every sample, as in the main study. Its integrator starts at zero at the switch.
- There is no switch back.
- No gain, threshold, funnel parameter or widening parameter is changed. The switching rule is the only addition, and it was chosen before the run.

## Conditions and trials

- The same 12 conditions as the disturbance stress test: a pulse (50 ms) or load step (1 s) of amplitude A ∈ {2.5, 5, 10, 15, 20, 30} N m on both links.
- The same seeds, 6001–6020, and the same draws.
- Controllers: Proposed, Proposed + fallback and PID+AW. Proposed and PID+AW are run again, and their outcomes must match `dist.txt`.

## Outcomes

1. Trials (of 20) that left the prescribed funnel.
2. Trials that lost stability (max |e_i| > 1 rad or a non-finite value).
3. Median peak max_t max_i |e_i|/ρ_i.
4. Mean RMSE_sum over the trials that did not diverge.
5. For the switched controller:
   - the number of trials in which it switched;
   - the median switching time after the onset of the disturbance.
6. Exact two-sided McNemar tests on outcomes 1 and 2, paired trials, for two comparisons:
   - Proposed + fallback against PID+AW;
   - Proposed + fallback against Proposed.

## Nominal check

- 50 Monte-Carlo trials with the seeds of the main study (1–50).
- Expected: the switched controller never switches, because the drives never saturate there, and its results equal those of the proposed controller.
- Reported: the number of switches and the largest difference in RMSE_sum.

## Reporting rules

- All conditions, controllers and outcomes above are reported, whatever they show.
- If the switch does not help, or makes things worse in some conditions, this is reported.
- No condition, trial, outcome or rule is added, removed or changed after the run.
