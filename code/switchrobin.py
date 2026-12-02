"""Post-switch surface-temperature times for the switching Robin slab problem.

u_t = u_xx on (0,1), u_x(0)=0, u_x(1)+B(t)u(1)=0, u(x,0)=1, B=B1 on (0,ts), B2 after.
theta_s = 1 - u(1,t).  tau* = time (after ts) of the surface-temperature minimum,
tau_c = recovery time, theta_s(ts+tau_c) = theta_s(ts).

Two evaluation routes for the post-switch surface quantities:
  * 'D' (Duhamel/Volterra, small tau): u(1,ts+tau) = U1(ts+tau) + Delta*int_0^tau G2(s) U1(ts+tau-s) ds,
    with G2 the half-line Robin kernel at the boundary (slab correction < 1e-20 for tau <= 0.02);
  * 'S' (two-stage eigenfunction series, tau >= 1e-3), as in the manuscript, Sect. 6.
This module is new code written for the extension study; the original repository is untouched.
"""
import numpy as np
from scipy.special import erfcx
from scipy.optimize import brentq

SQPI = np.sqrt(np.pi)


def robin_roots(B, M):
    """First M roots of zeta*sin(zeta) = B*cos(zeta), zeta_k in [k pi, k pi + pi/2)."""
    k = np.arange(M, dtype=float)
    if B == 0.0:
        return k * np.pi
    # solve (k pi + d) tan d = B for d in (0, pi/2) by safeguarded Newton
    d = np.where(k == 0, np.arctan(np.sqrt(B)) if B < 1 else np.minimum(np.sqrt(B), 1.3),
                 np.arctan(B / np.maximum(k * np.pi, 1e-300)))
    d = np.clip(d, 1e-300, np.pi / 2 - 1e-12)
    for _ in range(100):
        z = k * np.pi + d
        f = z * np.sin(d) - B * np.cos(d)          # = cos(d) * (z tan d - B)
        fp = np.sin(d) + z * np.cos(d) + B * np.sin(d)
        dn = d - f / fp
        dn = np.where(dn <= 0, d / 2, dn)
        dn = np.where(dn >= np.pi / 2, (d + np.pi / 2) / 2, dn)
        if np.max(np.abs(dn - d)) < 1e-17 * np.max(np.abs(d) + 1e-300) and _ > 3:
            d = dn
            break
        d = dn
    # small B, k = 0: refine with series-safe Newton on z tan z = B
    return k * np.pi + d


def sinc(x):
    return np.sinc(x / np.pi)


def norm2(z):
    return 0.5 * (1.0 + sinc(2.0 * z))


def halfline_G(B, s):
    """Half-line Robin heat kernel at the boundary point: (pi s)^-1/2 - B erfcx(B sqrt s)."""
    s = np.asarray(s, dtype=float)
    return 1.0 / np.sqrt(np.pi * s) - B * erfcx(B * np.sqrt(s))


class Problem:
    def __init__(self, B1, B2, ts, M=600):
        assert B1 > 0 and B2 >= 0 and ts > 0
        self.B1, self.B2, self.ts = float(B1), float(B2), float(ts)
        self.D = self.B1 - self.B2
        self.z = robin_roots(self.B1, M)
        self.c = sinc(self.z) / norm2(self.z)                    # u = sum c_m e^{-z^2 t} cos(z x)
        self.cz = self.c * np.cos(self.z)
        self.w = robin_roots(self.B2, M)
        self.Nw = norm2(self.w)
        # pre-switch profile coefficients a_m = c_m e^{-z_m^2 ts}
        self.a = self.c * np.exp(-self.z ** 2 * self.ts)
        # second-stage coefficients beta_n = int u0 cos(w_n x)
        I = 0.5 * (sinc(self.z[:, None] - self.w[None, :]) + sinc(self.z[:, None] + self.w[None, :]))
        self.beta = self.a @ I
        self.bn = self.beta * np.cos(self.w) / self.Nw           # u(1,ts+tau) = sum bn e^{-w^2 tau}
        self.An = self.w ** 2 * self.bn                          # theta_s'(ts+tau) = sum An e^{-w^2 tau}
        # pre-switch functionals
        self.U0 = float(np.sum(self.a * np.cos(self.z)))
        self.P = float(np.sum(self.a * self.z ** 2 * np.cos(self.z)))        # p(1) = -u0''(1)
        self.P2 = -float(np.sum(self.a * self.z ** 4 * np.cos(self.z)))      # p''(1) = d/dt p(1); p = sum a z^2 cos(zx)
        self.ubar = float(np.sum(self.a * sinc(self.z)))
        # a1 = int u0 cos(pi x), m2 = int u0 x^2
        z = self.z
        self.a1 = float(np.sum(self.a * 0.5 * (sinc(z - np.pi) + sinc(z + np.pi))))
        m2 = np.where(np.abs(z) < 1e-8, 1.0 / 3.0,
                      (z ** 2 * np.sin(z) + 2 * z * np.cos(z) - 2 * np.sin(z)) / np.where(z == 0, 1, z ** 3))
        self.m2 = float(np.sum(self.a * m2))
        # Gauss-Legendre nodes for Duhamel integrals in s = sqrt(sigma)
        self.gx, self.gw = np.polynomial.legendre.leggauss(80)

    # ---------- unswitched first-stage surface quantities, t measured from ts ----------
    def U1(self, tau):
        return np.sum(self.cz * np.exp(-self.z ** 2 * (self.ts + tau)))

    def dU1(self, tau):   # U1(ts+tau) - U1(ts), cancellation free
        return np.sum(self.a * np.cos(self.z) * np.expm1(-self.z ** 2 * tau))

    def P1(self, tau):    # surface heating rate of the unswitched problem
        return np.sum(self.cz * self.z ** 2 * np.exp(-self.z ** 2 * (self.ts + tau)))

    # ---------- route D (small tau) ----------
    def _duhamel(self, tau, f):
        """int_0^tau G2(sigma) f(tau - sigma) d sigma with sigma = s^2 (removes the 1/sqrt singularity)."""
        r = np.sqrt(tau)
        s = 0.5 * r * (self.gx + 1.0)
        ws = 0.5 * r * self.gw
        # 2 s G2(s^2) = 2/sqrt(pi) - 2 s B2 erfcx(B2 s): smooth
        k = 2.0 / SQPI - 2.0 * s * self.B2 * erfcx(self.B2 * s)
        vals = np.array([f(tau - si * si) for si in s])
        return float(np.sum(ws * k * vals))

    def dtheta_D(self, tau):
        """theta_s(ts+tau) - theta_s(ts) by the Duhamel route."""
        return -(self.dU1(tau) + self.D * self._duhamel(tau, self.U1))

    def slope_D(self, tau):
        """theta_s'(ts+tau) by the Duhamel route (slope identity in Volterra form)."""
        return (self.P1(tau) - self.D * self.U0 * halfline_G(self.B2, tau)
                + self.D * self._duhamel(tau, self.P1))

    # ---------- route S (spectral, tau >= ~1e-3) ----------
    def dtheta_S(self, tau):
        return self.U0 - float(np.sum(self.bn * np.exp(-self.w ** 2 * tau)))

    def slope_S(self, tau):
        return float(np.sum(self.An * np.exp(-self.w ** 2 * tau)))

    # ---------- combined ----------
    TSW = 5e-3

    def slope(self, tau):
        return self.slope_D(tau) if tau < self.TSW else self.slope_S(tau)

    def dtheta(self, tau):
        return self.dtheta_D(tau) if tau < self.TSW else self.dtheta_S(tau)

    def theta_s(self, tau):
        return 1.0 - self.U0 + self.dtheta(tau)

    # ---------- characteristic times ----------
    def tau_star(self):
        if self.B2 >= self.B1:
            return np.nan
        if self.B2 == 0.0:
            return np.inf
        g = min(max(self.eps ** 2 / np.pi, 1e-16), 0.05)
        lo, hi = g, g
        while self.slope(lo) > 0:
            lo /= 2.0
        while self.slope(hi) < 0:
            hi *= 2.0
            if hi > 1e9:
                return np.inf
        if lo == hi:
            lo = hi / 2.0
        f = lambda lt: self.slope(np.exp(lt))
        lt = brentq(f, np.log(lo), np.log(hi), xtol=1e-14, rtol=1e-15, maxiter=500)
        return float(np.exp(lt))

    def tau_c(self, tstar=None):
        if self.B2 >= self.B1:
            return np.nan
        if self.B2 == 0.0:
            return np.inf
        ts_ = self.tau_star() if tstar is None else tstar
        lo, hi = ts_, ts_ * 2.0
        while self.dtheta(hi) < 0:
            lo, hi = hi, hi * 2.0
            if hi > 1e12:
                return np.inf
        f = lambda lt: self.dtheta(np.exp(lt))
        lt = brentq(f, np.log(lo), np.log(hi), xtol=1e-15, rtol=1e-15, maxiter=500)
        return float(np.exp(lt))

    # ---------- asymptotic predictions ----------
    @property
    def eps(self):
        return self.D * self.U0 / self.P

    def pred_small(self):
        e = self.eps
        lead = e * e / np.pi
        corr = e * e / (np.pi * (1.0 + self.B2 * e) ** 2)
        kappa = ((16.0 / 3.0) * (self.P / self.U0 - self.B1 ** 2) + 8.0 * self.P2 / self.P) / np.pi
        return dict(tstar_lead=lead, tstar_corr=corr, tc_lead=4 * lead, tc_corr=4 * corr,
                    ratio2=4.0 - kappa * e * e, kappa=kappa)

    def pred_neumann(self):
        B2 = self.B2
        L = np.log(self.ubar / self.U0)
        tstar_log = np.log(2 * np.pi ** 2 * self.a1 / (B2 * self.ubar)) / np.pi ** 2
        # two-mode (exact amplitudes) version
        tstar_2m = np.log(-self.An[1] / self.An[0]) / (self.w[1] ** 2 - self.w[0] ** 2)
        tc_lead = L / B2
        tc_two = L / B2 + L / 3.0 - self.m2 / (2 * self.ubar) - 1.0 / 6.0
        tc_1m = np.log(self.bn[0] / self.U0) / self.w[0] ** 2
        return dict(tstar_log=tstar_log, tstar_2m=tstar_2m, tc_lead=tc_lead, tc_two=tc_two,
                    tc_1m=tc_1m, L=L)
