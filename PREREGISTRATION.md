# Pre-registered acceptance criteria (frozen before any numerical result)

Written 2026-11-30, after the literature search and the derivations, before running any
solver. Thresholds are not to be changed after seeing results; deviations are reported.

Notation: B1 > B2 >= 0, Delta = B1 - B2, U0 = u(1,ts), P = p(1) = surface heating rate just
before the switch, eps = Delta*U0/P. tau* = time of minimum after switch, tau_c = recovery time
(theta_s(ts+tau_c) = theta_s(ts)).

Predictions under test
- P1  tau*  = eps^2/pi * (1 + O(eps))                     [leading small-Delta law]
- P1' tau*  = eps^2/(pi (1+B2 eps)^2) * (1 + O(eps^2))     [corrected law]
- P2  tau_c/tau* = 4 - kappa eps^2 + O(eps^3), kappa = (1/pi)[(16/3)(P/U0 - B1^2) + 8 P2/P]
- P3  tau*  = ln(2 pi^2 a1/(B2 ubar))/pi^2 + o(1) as B2 -> 0  (a1 = int u0 cos(pi x), ubar = int u0)
- P4  tau_c = L/B2 + [L/3 - m2/(2 ubar) - 1/6] + O(B2), L = ln(ubar/U0), m2 = int u0 x^2
- P5  tau_c/tau* -> infinity like pi^2 L /(B2 ln(1/B2))

Regimes: B1 in {0.5, 2, 10}, ts in {0.02, 0.1, 0.5} (9 regimes) plus the baseline B1=2, ts=0.1.
Small-Delta sweep: Delta/B1 in [1e-5, 1e-1]. Neumann sweep: B2 in [1e-7, 1e-1].

Acceptance thresholds
- A1 (P1): fitted log-log slope of tau* vs Delta over Delta/B1 in [1e-4, 1e-2] within 2 +/- 0.02
  in every regime; relative error of P1 decays with fitted exponent >= 0.9 in Delta.
- A1' (P1'): relative error of P1' decays with fitted exponent >= 1.8.
- A2 (P2): |tau_c/tau* - 4| <= 1e-3 at Delta/B1 = 1e-3 in every regime, and |ratio - 4 + kappa eps^2|
  decays with fitted exponent >= 2.7 in eps (i.e. O(eps^3)).
- A3 (P3): |tau* - prediction| decreasing as B2 -> 0, and <= 1e-3 (Fourier units) at B2 = 1e-6.
- A4 (P4): |tau_c - two-term prediction| decays with fitted exponent >= 0.9 in B2; relative error of
  L/B2 alone <= 1% at B2 <= 1e-3 in every regime.
- A5 (FV): the independent finite-volume solver reproduces tau* and tau_c of the series/Duhamel
  solver within 1e-3 relative (after Richardson extrapolation) in >= 8 selected cases.
- Practical validity range reported at 5% and 1% relative error, with no threshold tuning.

Decision gate: proceed to manuscript development only if (i) no prior source states the laws
(literature gate), (ii) P1-P4 are proved with remainders, (iii) A1-A5 hold in all regimes or the
failures are explained by a stated hypothesis of the theorems. Any failed criterion is reported.
