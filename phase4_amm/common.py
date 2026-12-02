"""Shared paths, unified numerical tolerances and the actuator slew-rate limiter (AMM revision)."""
import sys, os, warnings
H = os.path.dirname(os.path.abspath(__file__))
W = os.path.dirname(H)
for p in ('code', 'phase2_switching', 'phase3_revision'):
    sys.path.insert(0, os.path.join(W, p))
warnings.filterwarnings('ignore')
import numpy as np

# Unified tolerances (dimensionless theta = (T0 - T)/(T0 - Tinf)):
DELTA_THETA = 4.5e-6     # numerical reversal tolerance on cumulative decrease of theta_s (= 1e-4 K for a 22 K drop)
RATE_TOL = 1e-6          # relative tolerance in the local slew-rate check (round-off only)
LAYER = 5.0              # start-up layer: tau < (LAYER/N)^2 excluded from zero-tolerance rate tests


def slew_limit(t, c, R):
    """Exact output of a slew-rate limiter (|dh/dt| <= R) driven by a NON-INCREASING command c(t)
    sampled on t, starting at h(t0) = c(t0):  h(t) = max_{s<=t}(c(s) + R s) - R t.
    Piecewise-linear interpolation between samples is exact when the grid contains the kinks."""
    t = np.asarray(t, float); c = np.asarray(c, float)
    return np.maximum.accumulate(c + R * t) - R * t


def local_rate(t, h):
    """minimum discrete rate dh/dt (most negative)."""
    return float(np.min(np.diff(h) / np.diff(t)))


def drawdown(ths):
    run = np.maximum.accumulate(ths)
    return float(np.max(run - ths))


def strict_audit(tt, ths, P, N):
    """zero-tolerance surface-rate audit; returns dict."""
    s = np.diff(ths) / np.diff(tt) / P
    lay = tt[1:] >= (LAYER / N) ** 2
    m0 = tt >= (LAYER / N) ** 2
    return dict(min_rate_outside=float(np.min(s[lay])), min_rate_all=float(np.min(s)),
                n_neg_outside=int(np.sum(s[lay] < 0)), decrease_outside=drawdown(ths[m0]), decrease_all=drawdown(ths))
