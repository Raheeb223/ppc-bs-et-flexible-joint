# Refined narrowest funnel: protocol fixed before the run

Written on 26 November 2026, before any prediction or simulation described below was computed.

## Purpose

Proposition 1 linearizes the closed loop at the centre of the funnel, ξ = e/ρ = 0. In the six configurations already tested, the observed narrowest funnel is 2–39 % wider than this prediction, and the gap differs between configurations.

Our hypothesis is that the loop does not run at ξ = 0. At a normalized error ξ ≠ 0, the incremental gains of the controller change:
- the incremental funnel stiffness, d(λRε)/de = (λ/ρ²)·h(ξ), with h(ξ) = (1 + 2ξ·atanh ξ)/(1 − ξ²)²;
- the incremental position gain, k₁·m(ξ), with m(ξ) = 1 − 2ξ·atanh ξ.

The refined prediction replaces λ by λ·h̄ and k₁ by k₁·m̄ in the linearization of Appendix B. Here h̄ and m̄ are the averages of h(ξ(t)) and m(ξ(t)) along the motion.

The funnel-width sweep of the main study shows that the tracking error hardly depends on the funnel width: median RMSE_sum is 20.4–21.4 mrad from ρ∞ = 0.04 to 0.12. We therefore take ξ_i(t) = e_i(t)/ρ, where e_i(t) is recorded once per configuration at the reference width ρ_ref = 0.08 rad.

## Prediction (fixed before the run)

For each configuration:
1. Run the fixed funnel at ρ∞ = 0.08 on seeds 5001–5010. Record e_i(t) for t ≥ 2 s, pooled over the trials, separately for each joint.
2. For a candidate final width ρ, compute
   - h̄_i(ρ) = mean of h(min(|e_i|/ρ, 0.999)),
   - m̄_i(ρ) = mean of m(min(|e_i|/ρ, 0.999)).
3. Compute the critical width with the linearization of Appendix B, using Λ·diag(h̄) and K₁·diag(m̄). Use the same grid of link-2 angles, the same payload phases and the same correction for the transient of the funnel as the original prediction (`predicted_width`). This gives the refined prediction ρ*₂.
   - For ET-PPC, the corresponding substitutions are 1/ρ² → h̄/ρ² and K₁ₚ → K₁ₚ·m̄.

## Validation

**Observed narrowest width.** On the grid ρ∞ = 0.030, 0.035, …, 0.110 (step 0.005), this is the smallest grid value w such that, at w and at every wider grid value, none of the 10 fixed-funnel trials (seeds 5001–5010) left the funnel. The observed limit then lies in (w − 0.005, w].

**Configurations.**
- **The six configurations already tested**, with unchanged settings. For these, the refined prediction is a post-hoc explanation and is reported as such.
- **Three new configurations**, predicted before they are simulated at any width other than ρ_ref:
  - Proposed, Λ×2;
  - Proposed, k₁ = 4 s⁻¹;
  - Proposed, ω_f = 40 rad/s.

**Outcomes reported for every configuration:**
- the original prediction ρ*;
- the refined prediction ρ*₂;
- the observed interval;
- the relative error of both predictions with respect to the upper end w of the interval.

**Criterion, fixed in advance.** The refinement is called an improvement if its mean absolute relative error over all nine configurations is smaller than that of the original prediction, and if it is within 10 % of w for at least two of the three new configurations. Both results are reported whatever they are.

## Reporting rules

- All configurations and outcomes are reported.
- The estimator (mean of h and m, the pooled samples with t ≥ 2 s, ρ_ref = 0.08) is not changed after the run.
- Coding errors found after the run are fixed, the whole study is rerun, and the fix is recorded below.

## Record of changes after the run

(none)
