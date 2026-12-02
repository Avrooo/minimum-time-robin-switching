"""Exact minimum-duration convection switching (fixed-surface-temperature auxiliary solution).

Post-switch time tau = t - ts. Dirichlet-hold ('hold') solution w: heat equation from u0 with
w(1,tau) = U0 = u0(1), w_x(0) = 0. Hold coefficient B_D(tau) = -w_x(1,tau)/U0.
Theorem (report): every admissible schedule satisfies B >= B_D; the unique optimum is max(B_D, B2);
T* solves B_D(T*) = B2.

Two independent routes for B_D:
  'V' Volterra / Dirichlet step kernel:  U0 B_D = B1 U1(tau) - int_0^tau K(s) P1(tau-s) ds,
      K(s) = sum_n 2 exp(-mu_n^2 s) = (pi s)^-1/2 sum_k (-1)^k exp(-k^2/s),  mu_n = (n+1/2) pi
  'S' Dirichlet eigen-series of w:       U0 B_D = sum_n d_n mu_n sin(mu_n) exp(-mu_n^2 tau)
"""
import os, sys
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'code'))
from switchrobin import Problem, sinc  # noqa: E402

SQPI = np.sqrt(np.pi)


def Kdir(s):
    s = np.asarray(s, dtype=float)
    out = np.empty_like(s)
    small = s <= 0.1
    ss = s[small]
    k = np.arange(1, 6)[:, None]
    out[small] = (1 + 2 * np.sum((-1.0) ** k * np.exp(-k ** 2 / ss[None, :]), axis=0)) / np.sqrt(np.pi * ss)
    sl = s[~small]
    mu = (np.arange(60) + 0.5)[:, None] * np.pi
    out[~small] = np.sum(2 * np.exp(-mu ** 2 * sl[None, :]), axis=0)
    return out


class Hold:
    def __init__(self, B1, ts, M=600, Nd=4000):
        self.B1, self.ts = float(B1), float(ts)
        self.pr = Problem(B1, B1, ts, M=M)        # unswitched quantities
        pr = self.pr
        self.U0, self.P, self.ubar = pr.U0, pr.P, pr.ubar
        mu = (np.arange(Nd) + 0.5) * np.pi
        self.mu = mu
        I = 0.5 * (sinc(pr.z[:, None] - mu[None, :]) + sinc(pr.z[:, None] + mu[None, :]))
        self.d = 2.0 * (pr.a @ I - self.U0 * np.sin(mu) / mu)      # u0 - U0 = sum d_n cos(mu_n x)
        self.D0 = 0.5 * self.d[0]                                  # int (u0-U0) cos(pi x/2)
        self.gx, self.gw = np.polynomial.legendre.leggauss(64)

    # ---- route V ----
    def _conv(self, tau):
        """int_0^tau K(s) P1(tau-s) ds; s = y^2 on [0, min(tau, 0.1)], composite Gauss beyond."""
        pr = self.pr
        a = min(tau, 0.1)
        r = np.sqrt(a)
        y = 0.5 * r * (self.gx + 1); wy = 0.5 * r * self.gw
        s = y * y
        k2 = 2 * y * Kdir(s)                     # smooth: 2/sqrt(pi) * (1 + 2 sum (-1)^k e^{-k^2/s})
        P1 = np.array([pr.P1(tau - si) for si in s])
        tot = float(np.sum(wy * k2 * P1))
        if tau > 0.1:
            edges = np.linspace(0.1, tau, int(np.ceil((tau - 0.1) / 0.25)) + 1)
            for lo, hi in zip(edges[:-1], edges[1:]):
                s = 0.5 * (hi - lo) * (self.gx + 1) + lo
                P1 = np.array([pr.P1(tau - si) for si in s])
                tot += float(np.sum(0.5 * (hi - lo) * self.gw * Kdir(s) * P1))
        return tot

    def BD_V(self, tau):
        if tau == 0:
            return self.B1
        return (self.B1 * self.pr.U1(tau) - self._conv(tau)) / self.U0

    # ---- route S ----
    def BD_S(self, tau):
        return float(np.sum(self.d * self.mu * np.sin(self.mu) * np.exp(-self.mu ** 2 * tau))) / self.U0

    def BD(self, tau):
        return self.BD_V(tau) if tau < 2e-3 else self.BD_S(tau)

    def Tstar(self, B2, route='auto'):
        if B2 >= self.B1:
            return 0.0
        if B2 <= 0:
            return np.inf
        f = {'V': self.BD_V, 'S': self.BD_S, 'auto': self.BD}[route]
        lo = 1e-16
        hi = 1e-12
        while f(hi) > B2:
            lo, hi = hi, hi * 2
            if hi > 1e4:
                return np.inf
        lt = brentq(lambda l: f(np.exp(l)) - B2, np.log(lo), np.log(hi), xtol=1e-13, rtol=1e-14)
        return float(np.exp(lt))

    # ---- asymptotics ----
    def weak(self, B2):
        eps = (self.B1 - B2) * self.U0 / self.P
        return dict(eps=eps, T_weak=np.pi * eps ** 2 / 4)

    def neumann(self, B2):
        return 4 / np.pi ** 2 * np.log(np.pi * self.D0 / (self.U0 * B2))


# ---------------- weak-limit ramp constants c_g ----------------
def Psi(gprime, x, n=4000):
    """Psi_g(x) = int_0^{min(x,1)} g'(y)(x-y)^{-1/2} dy  (y = x - v^2 substitution near x)."""
    up = min(x, 1.0)
    # substitution y = x - v^2: dy = -2 v dv, (x-y)^{-1/2} = 1/v  -> 2 int g'(x - v^2) dv, v in [sqrt(x-up), sqrt(x)]
    v0, v1 = np.sqrt(x - up), np.sqrt(x)
    gx, gw = np.polynomial.legendre.leggauss(200)
    # split to handle g' singular at y = 0 (v = sqrt(x)): second substitution v = sqrt(x) - w^2
    m = 0.5 * (v0 + v1)
    v = 0.5 * (m - v0) * (gx + 1) + v0
    tot = np.sum(0.5 * (m - v0) * gw * 2 * gprime(x - v ** 2))
    wmax = np.sqrt(v1 - m)
    w = 0.5 * wmax * (gx + 1)
    v = v1 - w ** 2
    tot += np.sum(0.5 * wmax * gw * 2 * gprime(np.maximum(x - v ** 2, 1e-300)) * 2 * w)
    return float(tot)


SHAPES = {
    'linear': (lambda y: y, lambda y: np.ones_like(y)),
    'sqrt': (lambda y: np.sqrt(y), lambda y: 0.5 / np.sqrt(y)),
    'cosine': (lambda y: 0.5 * (1 - np.cos(np.pi * y)), lambda y: 0.5 * np.pi * np.sin(np.pi * y)),
    'exponential': (lambda y: (1 - np.exp(-3 * y)) / (1 - np.exp(-3)), lambda y: 3 * np.exp(-3 * y) / (1 - np.exp(-3))),
}


def c_shape(name):
    gp = SHAPES[name][1]
    xs = np.concatenate([np.linspace(1e-4, 1, 400), np.linspace(1, 3, 100)])
    vals = [Psi(gp, x) for x in xs]
    i = int(np.argmax(vals))
    from scipy.optimize import minimize_scalar
    lo, hi = xs[max(i - 1, 0)], xs[min(i + 1, len(xs) - 1)]
    res = minimize_scalar(lambda x: -Psi(gp, x), bounds=(lo, hi), method='bounded', options={'xatol': 1e-10})
    return float((-res.fun) ** 2), float(res.x)


# ---------------- weak rate-constrained law ----------------
def f_rate(lam):
    """T_R / T* in the weak limit as a function of lambda = R T*/Delta."""
    if lam <= np.pi ** 2 / 16:
        return 1.0 / lam
    g = lambda x: (np.pi / (8 * lam)) * (x * np.arcsin(x ** -0.5) + np.sqrt(x - 1)) - 1
    x = brentq(g, 1.0, 1e8)
    return (np.pi ** 2 / 16) * x / lam ** 2


def phi_rate(tau, rho, a):
    """weak-optimal fraction phi(tau) under phi' <= rho; a = activation time."""
    tau = np.asarray(tau, float)
    x = tau / a
    out = rho * tau
    m = x > 1
    xm = x[m]
    out = np.where(m, 0, out)
    out[m] = (2 * rho * a / np.pi) * (xm * np.arcsin(xm ** -0.5) + np.sqrt(xm - 1))
    return np.minimum(out, 1.0)
