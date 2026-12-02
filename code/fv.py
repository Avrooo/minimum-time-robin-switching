"""Independent finite-volume solver for the switching Robin slab (no eigenfunctions, no roots).

theta_t = theta_xx on (0,1); theta_x(0)=0; theta_x(1) = B(t) (1 - theta(1)); theta(x,0) = 0.
Cell-centred uniform mesh, surface value from a second-order one-sided relation,
Crank-Nicolson in time with two backward-Euler (Rannacher) steps after t=0 and after ts,
time levels graded as t = (k ds)^2 from each discontinuity to resolve the sqrt singularity.
"""
import numpy as np
from scipy.linalg import solve_banded


class FV:
    def __init__(self, N):
        self.N = N
        self.h = 1.0 / N

    def _operator(self, B):
        """Return (diag, lower, upper, rhs_const, surf) for A theta + r where theta' = A theta + r."""
        N, h = self.N, self.h
        lo = np.zeros(N); di = np.zeros(N); up = np.zeros(N)
        # interior faces: flux (theta_{i+1}-theta_i)/h
        for_i = np.arange(N)
        di[:] = 0.0
        # face i+1/2 between cells i and i+1 (i = 0..N-2)
        di[:-1] -= 1.0 / h ** 2
        up[:-1] += 1.0 / h ** 2      # coefficient of theta_{i+1} in cell i
        di[1:] -= 1.0 / h ** 2
        lo[1:] += 1.0 / h ** 2       # coefficient of theta_{i-1} in cell i
        # left face: zero flux. right face: q = B (1 - theta_s),
        # theta_s from (8 theta_s - 9 theta_N + theta_{N-1})/(3h) = B (1 - theta_s)
        den = 8.0 / (3.0 * h) + B
        # theta_s = (B + (9 thN - thN1)/(3h)) / den
        # q = B (1 - theta_s) = B (den - B - (9 thN - thN1)/(3h)) / den
        cN = -B * 9.0 / (3.0 * h) / den
        cN1 = B * 1.0 / (3.0 * h) / den
        r0 = B * (den - B) / den
        di[-1] += cN / h
        lo[-1] += cN1 / h
        rhs = np.zeros(N); rhs[-1] = r0 / h
        surf = (B / den, 9.0 / (3.0 * h) / den, -1.0 / (3.0 * h) / den)
        return di, lo, up, rhs, surf

    def _step(self, th, dt, ops, theta_cn):
        di, lo, up, rhs = ops
        N = self.N
        # (I - a dt A) th_new = (I + (1-a) dt A) th + dt r
        a = theta_cn
        Ath = di * th
        Ath[1:] += lo[1:] * th[:-1]
        Ath[:-1] += up[:-1] * th[1:]
        b = th + (1 - a) * dt * Ath + dt * rhs
        ab = np.zeros((3, N))
        ab[0, 1:] = -a * dt * up[:-1]
        ab[1, :] = 1.0 - a * dt * di
        ab[2, :-1] = -a * dt * lo[1:]
        return solve_banded((1, 1), ab, b)

    def surface(self, th, surf):
        s0, s1, s2 = surf
        return s0 + s1 * th[-1] + s2 * th[-2]

    def run(self, B1, B2, ts, tau_end, K1, K2, n_rannacher=2):
        """Return arrays tau (post-switch times, tau=0 first) and surface theta."""
        th = np.zeros(self.N)
        op1 = self._operator(B1); op2 = self._operator(B2)
        # stage 1: t_k = ts (k/K1)^2
        tk = ts * (np.arange(K1 + 1) / K1) ** 2
        for k in range(K1):
            dt = tk[k + 1] - tk[k]
            if k < n_rannacher:
                for _ in range(2):
                    th = self._step(th, dt / 2, op1[:4], 1.0)
            else:
                th = self._step(th, dt, op1[:4], 0.5)
        th_s0 = self.surface(th, op1[4])          # theta_s(ts) (continuous)
        # stage 2: tau_k = tau_end (k/K2)^2
        tau = tau_end * (np.arange(K2 + 1) / K2) ** 2
        out = np.empty(K2 + 1); out[0] = th_s0
        for k in range(K2):
            dt = tau[k + 1] - tau[k]
            if k < n_rannacher:
                for _ in range(2):
                    th = self._step(th, dt / 2, op2[:4], 1.0)
            else:
                th = self._step(th, dt, op2[:4], 0.5)
            out[k + 1] = self.surface(th, op2[4])
        return tau, out


def char_times(tau, th):
    """tau* from the discrete minimum (quadratic fit through 3 levels in sqrt(tau)),
    tau_c from cubic interpolation of the first upward crossing of theta_s(ts)."""
    d = th - th[0]
    i = int(np.argmin(d[1:])) + 1
    if i >= len(d) - 1:
        return np.nan, np.nan
    s = np.sqrt(tau[i - 1:i + 2]); y = d[i - 1:i + 2]
    c = np.polyfit(s, y, 2)
    s_star = -c[1] / (2 * c[0])
    tstar = s_star ** 2
    j = np.where((d[i:-1] < 0) & (d[i + 1:] >= 0))[0]
    if len(j) == 0:
        return tstar, np.nan
    j = j[0] + i
    lo_, hi_ = max(j - 1, i), min(j + 3, len(d))
    ss = np.sqrt(tau[lo_:hi_]); yy = d[lo_:hi_]
    cc = np.polyfit(ss, yy, len(ss) - 1)
    roots = np.roots(cc)
    roots = roots[np.isreal(roots)].real
    roots = roots[(roots >= np.sqrt(tau[j]) - 1e-12) & (roots <= np.sqrt(tau[j + 1]) + 1e-12)]
    tc = roots[0] ** 2 if len(roots) else np.nan
    return tstar, tc
