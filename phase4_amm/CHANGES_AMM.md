# AMM version: changes against the pre-experimental v2 manuscript

All earlier manuscripts, results and archives are preserved unchanged, including failed runs and superseded results.

## Task 1: mathematical and numerical corrections
- **Actuator model (§9.1).** The v2 form `max(c, h1-Rt, h2)` bounded only the *average* rate. It is replaced by the exact slew-rate limiter `h(t) = max_{s<=t}[c(s)+Rs] - Rt`.
  - The v2 form violated the bound for the slow-actuator cosine ramp (−1.093 R). The corrected strict duration for plate A is 532 s, not 444 s.
  - The PCHIP-interpolated candidate exceeded R by up to 2.8% before limiting.
  - The local rate of every realised schedule is now checked on the solver grid (Table 10 caption, Table S5).
- **Robin replay of the candidate (§7.6, Table S3).** All 31 Dirichlet-hold runs were replayed as prescribed Robin schedules, on three grids.
  - With zero tolerance, 69 of 93 replays show tiny negative rates.
  - The cumulative decrease is ≤ 7.1e-8, which is 63× below the tolerance.
  - There is no post-hold decrease, and the local rate is ≥ −1.0000001 R.
- **Unified tolerance (§7.1, §7.4).** δθ = 4.5e-6 is used for cumulative decrease throughout. The archived slope criterion was reconciled against it (Table S1):
  - All 65 archived durations satisfy δθ.
  - The square-root ramp is the exception: its finite-amplitude penalty is set by an initial reversal smaller than δθ.
  - For the weak cases the absolute tolerance is not meaningful, which the manuscript now states.
- **Feedback claims (§10).** The claim that feedback attains each sample's T* was removed. The manuscript now explains why no realisable controller does this and states that no controller was designed.

## Task 2: optimal-control benchmark (§8, Tables 7–8, Figs 7–8)
- **Convex LP transcription** (flux as control, HiGHS, bisection, feasibility-monotonicity scan):
  - 5 regimes and 3 meshes, plus separate N and K refinement.
  - First-order convergence to T*; extrapolated gap ≤ 0.03% in four regimes and −1.30% in the pre-asymptotic weak case.
  - Residuals ≤ 1e-8.
  - Independent Crank–Nicolson replay exceeds δθ only for plate B on the finest mesh (7.6e-5).
- **Rate-bounded non-convex NLP** (single shooting, SLSQP, 7 starts, 3 meshes, 8 problems):
  - 164 of 165 starts converged, with spread ≤ 1.4e-8.
  - It converges to the candidate's duration within 0.7% after extrapolation.
  - No global optimality is claimed.
- **Sparse simultaneous LP.** HiGHS reported numerical difficulties, so this formulation was replaced (recorded in §10).

## Task 3: robustness (§9.4, Table 11, Fig. 10)
- **Frozen schedules.** Derived on the original 200 samples (seed 7) with the corrected actuator: candidate stretch 1.62 and 1.67, plus square-root, exponential, cosine and linear ramps.
- **Fresh samples.** The frozen schedules were tested on 1000 fresh samples per plate (seed 20261201) and on the 16 box corners.
- **Result: they are not robust everywhere.**
  - The robust candidate failed on 3/1000 (A) and 8/1000 (B), with rebound up to 0.46 K.
  - The frozen standard ramps failed on 18 samples in total.
  - All failures lie in the joint tail (low k, high h1, low h2), and the most adverse corner fails for every schedule.
- This is reported as sampled, not guaranteed, robustness.

## Task 4: figures
| Figure | Content |
|---|---|
| A (Fig. 1) | Model |
| B (Fig. 2) | Mechanism |
| C (Fig. 3) | Theorem / forbidden region |
| D (Fig. 4) | Regime maps |
| E (Fig. 7) | Convergence and residuals |
| F (Fig. 8) | Analytical vs benchmark |
| G (Fig. 10) | Fresh-sample validation |

Consolidated figures:
- Old Figs 4 and 5 → Fig. 6.
- Old Figs 7–11 → Fig. 9.
- Old Fig. 1 → Fig. 2.
- Old Figs 2 and 3 → Figs 3 and 4.

## Task 5: references
New or updated:
- Casas & Mateos (Appl. Math. Optim. 2026).
- Huntul, Dekhkonov & Nematjonova (AIMS Math. 2026).
- Menezes & Límaco (EECT 2026).
- Zhou, Cao, Jain & Li (IJTS 2026).
- Friedlich, Gottschalk & Vossen (2024).
- Hömberg, Krumbiegel & Rehberg (2013).
- Lenhart & Wilson (1993).
- HiGHS and SLSQP.

Table 1 compares control variable, objective, constraints and guarantee for each.

Items to confirm before submission:
- **Casas & Mateos.** Volume and article number.
- **Menezes & Límaco.** Volume and pages, and the control variable.
- **Vossen.** No 2026 paper by Vossen was found. The 2024 Friedlich–Gottschalk–Vossen paper is cited instead; replace it if a specific 2026 item was meant.
- **Hömberg et al.** Volume and pages: confirm against the publisher.

## Task 6: positioning
- The manuscript is presented as a completed analytical and computational study.
- The experimental protocol has moved to Supplementary §S1 as future work.
- PLA and steel are described as computational demonstrations.
- All limitations, failed tests and deviations are retained in §10 and Appendix B.
