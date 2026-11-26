# Protocol: sensitivity to the servo gain and trigger threshold, and implementation effects

Written on 2026-11-26, before either test was run. The drive-specification table of Proposition 1 (`DESIGN=1`, `design_table.txt`) was computed first, because it involves no simulation; the predictions below use it. A first run of that table printed 0 for the drives whose linearization is unstable at every width; this was corrected (they are now marked as unstable) before this protocol was written.

## Purpose

1. Theorem 1 requires a fast enough servo, `k_p >= k_p*`, and the event trigger has a threshold `delta(t) = delta_1 + delta_2 exp(-delta_3 t)`. The test checks how sensitive the results of the main study are to these two choices.
2. The simulations of the main study include sampling (1 ms), a 4 ms actuator lag and measurement noise, but no network delay and no quantization. The second test adds both.

## Test A: sensitivity (`SENS=1`)

- Proposed controller, gains of Table 4, funnel `rho_inf = 0.08` rad, the 50 Monte-Carlo trials of the main study (seeds 1–50).
- One change at a time:
  - nominal (`k_p = 400`, `delta_1 = 1.2` N m). This must reproduce the main study.
  - `k_p` = 225, 900 or 1600, with `k_v = 2 sqrt(k_p)` (critically damped servo).
  - `delta_1` = 0.6, 2.4 or 4.0 N m.
- Recorded: trials that left the funnel, trials that lost stability, mean RMSE_sum, update rate, minimum inter-event time, saturated samples, median of `max |e|/rho`.

**Predictions:**
- (A1) The nominal row reproduces the main study: 0 trials left, a mean RMSE of 20.7 mrad and an update rate of 29.3 %.
- (A2) Predicted narrowest widths at 4 ms lag and `omega_f = 60` rad/s: 0.059 (k_p = 225), 0.049 (900) and 0.048 (1600) rad. All are below 0.08 rad, so no trial leaves the funnel at any k_p.
- (A3) No trial leaves the funnel at any `delta_1`. The update rate falls, and the RMSE rises, as `delta_1` increases.

## Test B: implementation effects (`FIDEL=1`)

- Controllers 1–7 of the main study, the 50 Monte-Carlo trials (seeds 1–50).
- Two conditions:
  - (B-2) network delay of 2 ms on every controller-to-drive packet (the drives apply a packet 2 samples after it is sent), 16-bit encoders on `q` and `theta` (step `2 pi / 2^16` rad), and a 12-bit torque command over `+-u_max` (step `120/2^12` N m);
  - (B-5) the same with a delay of 5 ms.
- The local drive servo keeps its own sensors without delay. Controllers without event triggering send a packet at every sample and receive the same delay.
- Recorded: as in test A, per controller.

**Predictions:**
- (B1) The quantization is far below the measurement noise (encoder step about 0.1 mrad against noise of 5 mrad), so its effect is negligible.
- (B2) At 2 ms, the proposed controller, PID+AW, BS and ET-PPC never leave the funnel, as in the main study, and the accuracy ranking of Table 6 does not change.
- (B3) At 5 ms, no firm prediction is made. The linearization of Proposition 1 does not model a delay, and the result is reported as observed.

## Reporting

All rows are reported, whatever the outcome. If a prediction fails, the paper says so.

## Record of changes after the run

(none)
