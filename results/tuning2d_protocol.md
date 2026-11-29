# Two-factor gain tuning: protocol fixed before the run

Written on 29 November 2026, before any simulation of the two-factor tuning was run.

## Purpose

The main study tunes each controller with one bandwidth factor χ. Its gains are multiplied by χⁿ, where n is the order of the gain in 1/s. This keeps the damping of the error dynamics fixed. A richer search could change the ranking in accuracy. This test gives every controller two independent factors and repeats the Monte-Carlo comparison with the gains it selects.

## Factors

Every controller gets a position-level factor χ_p and a velocity-level factor χ_v. With χ_p = χ_v = χ, the scaling of the main study is recovered.

| Controller | χ_p scales | χ_v scales |
|---|---|---|
| Proposed | k_1 by χ_p, Λ by χ_p² | κ by χ_v |
| PID+AW | K_p by χ_p², K_i by χ_p³ | K_d by χ_v |
| SMC | c by χ_p | K_s by χ_v², φ by χ_v |
| BS | k_1 by χ_p | k_2 by χ_v |
| NFTSMC | c_1 by χ_p^α, φ by χ_p^α | K_r by χ_v² |
| ET-PPC | K_1 by χ_p | K_2 and k_d by χ_v |

- Both factors are taken from 2^−1, 2^−0.75, …, 2^1.5, which gives 11 × 11 = 121 settings.
- 10 tuning trials per setting, with the seeds of the main tuning, 3001–3010.

## Selection

- **Rule of the main study:** the lowest mean RMSE_sum among the settings for which no tuning trial diverged, left the funnel or saturated the actuator. If no setting avoids saturation, the saturation condition is dropped for that controller.
- **Second rule, reported as well:** the same, but without the saturation condition for every controller.
- The one-factor choice of the main study lies on the diagonal of the grid, so the two-factor choice can only lower the tuning error.

## Evaluation

- 50 Monte-Carlo trials, seeds 1–50, with the gains of the main rule, for the six controllers.
- For each controller, report:
  - trials that left the funnel;
  - trials that lost stability;
  - mean RMSE_sum;
  - funnel margin;
  - saturated samples.
- Also report the ranking in mean RMSE_sum, compared with the Monte-Carlo table of the paper.
- Paired two-sided Wilcoxon tests of RMSE_sum, proposed against each baseline.

## Reporting rules

- All controllers, settings and outcomes are reported, whatever they show, including a change of the ranking.
- No factor, trial, outcome or rule is changed after the run.
