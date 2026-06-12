# Adaptive Prescribed-Performance Backstepping Control with Event-Triggered Actuation for a 2-DOF Flexible-Joint Manipulator

Reproducibility code for the manuscript on an **adaptive prescribed-performance backstepping controller with event-triggered actuation (PPC-BS-ET)** for a 2-DOF flexible-joint manipulator under payload variation. A single self-contained MATLAB script runs the full Monte-Carlo study, prints the results table and the Wilcoxon statistics, and regenerates all figures.

## Repository contents

| File | Description |
|------|-------------|
| `FJ_PPC_ETC.m` | Complete simulation: plant, all six controllers, 50-trial Monte-Carlo loop, metrics, figures, LaTeX table. |
| `figures/` | Output directory; the script writes `fig1.png … fig7.png` here. |
| `LICENSE` | MIT license. |
| `.gitignore` | Excludes generated figures and MATLAB temporary files. |

## Requirements

- **MATLAB R2020a or newer** (recommended). `exportgraphics` is used for figure export, with an automatic fallback to `print` on older releases.
- **Statistics and Machine Learning Toolbox** — required for `signrank` (Wilcoxon signed-rank test) and `boxplot` (Fig. 5).
- **GNU Octave** also runs the numerical core; install the `statistics` package for `signrank`/`boxplot`.

No external dependencies beyond the above.

## How to run

```matlab
% from the repository root
FJ_PPC_ETC
```

Runtime is a few minutes for the 50 trials (6 controllers × 12 s at 1 ms over 50 trials). Console output and figures appear on completion.

## What it produces

- A **Monte-Carlo results table** (mean ± std over 50 trials) for every metric and controller.
- A ready-to-paste **LaTeX table** matching Table II of the paper.
- The **Wilcoxon signed-rank test** of prescribed-performance violation, proposed vs. each baseline.
- A separate **Max err (q₂)** block in paper column order.
- **Seven figures** saved to `figures/` (tracking & funnel, torque & effort, adaptation & event-triggering, stability, Monte-Carlo box plots, performance summary, disturbance/ISS/FDI).

## Reproducibility

The run is fully seeded: a global `rng(42,'twister')` plus a per-trial `rng(trial+100,'twister')`. Results are therefore deterministic and identical across runs on a given MATLAB/Octave version. The numbers reported in the manuscript (Table II and Figs. 1–7) are produced directly by this script with the parameters as committed — no manual editing of outputs.

## Mapping to the manuscript

- **Table II** ← Sections 9 and 11 (console table and LaTeX table).
- **Figures 1–7** ← Section 10.
- **Controller gains and plant parameters** ← Sections 2 and 5 (single source of truth; change them there to explore alternatives).

## Controllers compared

1. **Proposed** — PPC backstepping with command filter, composite (payload + stiffness) adaptation, anti-windup, and event-triggered actuation.
2. **PID + anti-windup**
3. **Boundary-layer SMC**
4. **Backstepping**
5. **Non-singular fast terminal SMC (NFTSMC)**
6. **ET-PPC** — a recent-literature event-triggered prescribed-performance comparator (relative-threshold trigger, nominal model).

## Metrics

Computed over the 12 s horizon, averaged over 50 trials, with steady-state metrics evaluated after the first 0.5 s:
RMSE per joint `sqrt(mean(e^2))`; max error `max|e|`; chattering as the RMS applied-torque rate `sqrt(mean(du1^2)+mean(du2^2))`; ITAE `∫ t(|e1|+|e2|) dt`; control effort `∫ ||u||^2 dt`; prescribed-performance violation as the percentage of samples with `|e_i| ≥ rho_i` (overall and in post-step windows); step peak; and event-trigger rate.

## Note on adaptation

The payload and stiffness estimates are guaranteed **bounded** (projection + sigma-modification), not convergent: a tracking trajectory is not persistently exciting, so the estimates settle within their projection sets rather than converging to true values. The figures and text report them accordingly.

## Citation

This manuscript is currently under review. Please update with the final reference once available:

```bibtex
@article{sadman_ppcbset_flexiblejoint,
  author  = {Raheeb Sadman},
  title   = {Adaptive Prescribed-Performance Backstepping Control with
             Event-Triggered Actuation for a 2-DOF Flexible-Joint Manipulator},
  journal = {Manuscript under review},
  year    = {2026},
  note    = {Code: https://github.com/<your-username>/ppc-bs-et-flexible-joint}
}
```

## License

Released under the MIT License — see [`LICENSE`](LICENSE).
