# Three-link arm, gap diagnostic: protocol fixed before the run

Written on 29 November 2026, before any simulation below was run. This is a diagnostic, not a confirmatory test.

## Question

With the tuned gains (χ = 0.595), the narrowest fixed funnel on the three-link arm was about 2.6 times the prediction of Proposition 1: failures up to 0.115 rad, against a prediction of 0.044 rad. This diagnostic asks whether the gap comes from:
- **(i) the low tuned gains**, which make the tracking error large relative to the funnel, so that the error approaches the boundary, where the funnel stiffness grows; or
- **(ii) saturation of the drives.**

## Runs

All runs use the proposed controller with a fixed funnel, 10 trials per width, seeds 5001–5010, and final widths 0.030–0.150 rad in steps of 0.005 rad.

| Run | Bandwidth factor χ | Torque limit |
|---|---|---|
| A | 1.0 (the base gains, as in the two-link study) | 60 N m |
| B | 0.841 | 60 N m |
| C | 0.595 (tuned) | none (`umax = 1e9`) |

The predictions for A and B are computed and written to `three_link_diag_pred.txt` before their grids are run. C uses the prediction of `three_link_pred.txt`, 0.0444 rad.

## Reading

- **If (i):** the ratio of the observed limit to the prediction falls towards that of the two-link study (≤ 1.4) as χ rises from 0.595 to 1.
- **If (ii):** run C fails only at widths near the prediction.
- Both, neither or a mix may hold, and all outcomes are reported.

For every run, report:
- trials (of 10) that left the funnel at each width;
- the observed interval (W − 0.005, W];
- the ratio W/ρ*;
- the mean RMSE_sum at 0.150 rad.

## Reporting rules

- All runs are reported, whatever they show.
- No run, width or trial is changed after the predictions are written.
