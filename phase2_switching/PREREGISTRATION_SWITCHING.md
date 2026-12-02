# Pre-registered acceptance criteria: optimal convection switching (frozen before any simulation)

Written 2026-11-30 after the novelty search and the derivations, before any solver run for this phase.
Earlier files (report, PREREGISTRATION.md, results, failed tests) are preserved unchanged.

Problem: B(t) = B1 on (0, ts); on t >= ts any schedule B(t) >= 0 with B(t) = B2 for t >= ts + T.
Admissible: theta_s non-decreasing on [ts, inf). Minimal duration T*(B1, B2, ts).

Predictions under test
- E1 (exact) T* is the root of B_D(ts+T*) = B2, B_D = Dirichlet-hold flux / U0 (fixed-surface-temperature
  auxiliary solution); the unique optimal schedule is max(B_D, B2).
- W1 (weak) T* = (pi/4) eps^2 (1 + O(eps)), eps = Delta U0 / P; T*/tau*_inst -> pi^2/4.
- W2 (weak) optimal schedule -> square-root ramp B1 - Delta sqrt(tau/T*).
- W3 (weak) shape g on unit duration: T_g / tau*_inst -> c_g = (sup_x Psi_g(x))^2,
  Psi_g(x) = int_0^min(x,1) g'(y)(x-y)^(-1/2) dy; c_sqrt = pi^2/4, c_lin = 4, c_g >= pi^2/4.
- N1 (Neumann limit) T* = (4/pi^2) ln(pi D0 / (U0 B2)) + o(1), D0 = int (u0 - U0) cos(pi x/2).
- R1 (rate limit |dB/dt| <= R, weak) T_R/T* = f(lambda), lambda = R T*/Delta, f = 1/lambda for
  lambda <= pi^2/16, else root of (pi/(8 lambda)) [x arcsin(x^-1/2) + sqrt(x-1)] = 1, T_R = a x,
  a/T* = (pi/4)^2/lambda^2. Exact candidate: max-rate descent until theta_s' = 0, then hold theta_s.

Acceptance thresholds
- C1  Two independent semi-analytical routes for B_D (Volterra/Dirichlet kernel vs Dirichlet eigen-series)
      agree to <= 1e-8 relative in T* for all tested cases.
- C2  FV run with B = max(B_D, B2): hold-phase drift max|theta_s - theta_s(ts)| <= 1e-5 at N = 1600 and
      decreasing under refinement; after the hold no discrete decrease larger than 1e-7.
- C3  FV minimal duration of the time-compressed optimal schedule equals T* within 1% (Richardson).
- C4  For every ramp family and parameter set, FV minimal duration >= T* (no counterexample allowed,
      tolerance 0.5% for discretisation). In the weak regime (lambda_w = eps (B1 + ts^-1/2) <= 0.02),
      FV T_g / T* within 5% of c_g / (pi^2/4).
- C5  |T*/((pi/4) eps^2) - 1| decays with fitted exponent >= 0.9 in eps where lambda_w in [1e-4, 1e-2];
      |T*/tau*_inst - pi^2/4| <= 1e-2 at lambda_w = 1e-3.
- C6  Neumann limit: |T* - N1| <= 1e-3 at B2 = 1e-4 B1 and decreasing as B2 -> 0, in all 9 regimes.
- C7  Rate limit: exact candidate admissible (dB/dt >= -R (1 + 1e-3) on the hold arc; no reversal);
      weak regime: exact T_R / T* within 5% of f(lambda); no rate-feasible competitor tested is shorter
      than the candidate by more than 0.5%.
- C8  Exploratory, no threshold: whether T*/tau*_inst >= pi^2/4 holds over the parameter grid.
- C9  FV and semi-analytical T* agree within 1e-3 relative in >= 8 cases.

Regimes: B1 in {0.5, 2, 10}, ts in {0.02, 0.1, 0.5}; baseline B1 = 2, ts = 0.1.
Decision: proceed only if E1 (and its uniqueness) is proved, the novelty gate survives, and C1-C7, C9
hold or their failures are explained by stated hypotheses. Every failure is reported.

## Addendum before the main runs (method detail, thresholds unchanged)
A smoke test on one case (B1=2, ts=0.1, B2=1) showed that the first FV steps, where the diffusion
length sqrt(tau) is below about three cells, carry start-up artefacts in the discrete surface rate
(up to -0.69 P in the first step). Reversal is therefore assessed on tau >= (3h)^2. Weak-regime FV
cases use N = 1600 and 3200 so that sqrt(T*) spans at least 15 cells. No threshold was changed.
