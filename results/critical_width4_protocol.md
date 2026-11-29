# Narrowest funnel, four further configurations: protocol fixed before the run

Written on 29 November 2026, before any simulation of the configurations below was run.

## Purpose

Proposition 1 predicts the narrowest final funnel width ρ*_∞ from the linearized loop. It was checked in nine configurations, two of them predicted before they were simulated (`critical_width2_protocol.md`). This test adds four configurations. Each changes a drive or controller parameter that enters the linearization in a way that the √λ scaling does not capture. Every prediction is recorded before the configuration is simulated.

## Configurations

All other parameters are as in the main study, with the proposed controller and a fixed funnel.

1. Actuator lag 8 ms (`tau_lp = 0.008`; 4 ms in the main study).
2. Actuator lag 2 ms (`tau_lp = 0.002`).
3. Command-filter bandwidth ω_f = 100 rad/s (60 rad/s in the main study).
4. Velocity gain κ = 30 (`kap2 = 30`; 20 in the main study).

## Stage 1: predictions (`CRITW4=pred`)

- ρ*_∞ is computed with `predicted_width`, the computation of Proposition 1 used for the nine earlier configurations.
- The predictions are written to `critical_width4_pred.txt`, with the date and time, before stage 2 is run.
- The version with the measurement model is also recorded, for information.

## Stage 2: simulations (`CRITW4=grid`)

- Fixed funnel, final width on the grid 0.020–0.150 rad in steps of 0.005 rad.
- 10 trials per width, seeds 5001–5010, as for the earlier nine configurations.
- Observed limit: the first failing width counted from the widest. The observed interval is (W − 0.005, W].

## Criteria, fixed in advance

- (a) Necessity: at every grid width below the prediction, all 10 trials leave the funnel. This is the statement made for the nine earlier configurations.
- (b) Design margin: no trial leaves the funnel at widths of 1.4 ρ*_∞ or more, which is the 40% margin of design rule (1).
- For each configuration, report:
  - whether (a) and (b) hold;
  - the gap (W − 0.005)/ρ*_∞ − 1, as for the earlier configurations.

## Reporting rules

- All four configurations are reported, whatever they show, including predictions that fail (a) or (b).
- No configuration, width, trial or criterion is added, removed or changed after stage 1.
