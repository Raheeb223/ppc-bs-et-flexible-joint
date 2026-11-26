# Long-horizon saturation test: protocol fixed before the run

Written on 26 November 2026, before any simulation described below was run.

## Purpose

Theorem 3 assumes that the saturation excess of the drives has a finite integral (C3′). It then shows that the prescribed funnel is recovered after the last saturation.

Combined with Proposition 1, the analysis predicts when (C3′) can and cannot hold:

- **If ρ∞ is below the narrowest funnel ρ_c**, the loop is linearly unstable once the funnel has shrunk back to ρ∞. Saturation therefore cannot end for good. The widening funnel should then cycle: it widens during saturation, shrinks at the rate a once the drives are no longer saturated, falls below ρ_c again, and the drives saturate again.
- **If ρ∞ is clearly above the narrowest funnel**, saturation should end and the widening should return to zero.

With a = 0.1 1/s, one cycle takes several seconds, so the 12 s runs of the main study are too short to show it. This test runs for 60 s.

## Setup

- **Controller.** The proposed controller with the widening funnel and the gains of the nominal tuning. For contrast, the same controller with a fixed funnel is also run.
- **Run.** Duration 60 s; otherwise the nominal scenario. The reference continues unchanged after 12 s, and the payload stays at its last value of 1.1 kg (times the random factor of the trial) after 10 s.
- **Final widths.** ρ∞ ∈ {0.040, 0.045, 0.055, 0.070, 0.080} rad.
- **Trials.** 10 per width, with seeds 7001–7010. These seeds are used nowhere else.

## Predictions (fixed before the run)

The prediction ρ* = 0.051 rad is that of Proposition 1. The observed limit of the fixed funnel is between 0.055 and 0.060 rad.

| ρ∞ | Prediction |
|---|---|
| 0.040, 0.045 (below ρ*) | Saturation recurs. In most trials (at least 6 of 10), a drive saturates in the last 20 s (t ≥ 40 s), and the widening is still positive at t = 60 s. |
| 0.055 (between ρ* and the observed limit) | No prediction; reported only. |
| 0.070, 0.080 (above the observed limit) | Saturation ends. In at least 9 of 10 trials, no drive saturates for t ≥ 40 s, and the widening is zero (below 1 µrad) at t = 60 s. |

## Outcomes

For every width and both funnels:
1. the number of trials with saturation in t ≥ 40 s;
2. the number of trials with widening above 1 µrad at t = 60 s (widening funnel only);
3. the number of saturation episodes per trial, counting two episodes as separate when they are more than 0.5 s apart (median over the trials);
4. the time of the last saturated sample (median);
5. the number of trials that left the prescribed funnel, the number that left the widened funnel, and the number that diverged (max |e| > 1 rad).

## Reporting rules

- All widths, controllers and outcomes are reported, whatever they show, including a failed prediction.
- Coding errors found after the run are fixed, the whole test is rerun, and the fix is recorded below.

## Record of changes after the run

(none)
