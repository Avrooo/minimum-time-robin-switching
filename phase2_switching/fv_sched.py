"""Independent finite-volume solver for arbitrary convection schedules B(t) and a surface-hold mode.

theta_t = theta_xx, theta_x(0) = 0, theta_x(1) = B(t)(1 - theta(1)), theta(x,0) = 0.
Cell-centred uniform mesh, second-order one-sided surface closure, Crank-Nicolson with
Rannacher start after t=0 and after ts; post-switch levels tau_k = tau_end (k/K)^2.
No eigenfunctions, roots, kernels or series are used.
"""
import numpy as np
from scipy.linalg import solve_banded


class FVS:
    def __init__(self, N):
        self.N, self.h = N, 1.0 / N
        h = self.h
        self.lo = np.zeros(N); self.di = np.zeros(N); self.up = np.zeros(N)
        self.di[:-1] -= 1 / h ** 2; self.up[:-1] += 1 / h ** 2
        self.di[1:] -= 1 / h ** 2; self.lo[1:] += 1 / h ** 2

    # Robin closure: theta_s = (B + (9 thN - thN1)/(3h)) / (8/(3h) + B); flux q = B (1 - theta_s)
    def robin(self, B):
        h = self.h; den = 8 / (3 * h) + B
        di = self.di.copy(); lo = self.lo.copy(); r = np.zeros(self.N)
        di[-1] += (-B * 9 / (3 * h) / den) / h
        lo[-1] += (B / (3 * h) / den) / h
        r[-1] = (B * (den - B) / den) / h
        return di, lo, r

    def surf_robin(self, th, B):
        h = self.h; den = 8 / (3 * h) + B
        return (B + (9 * th[-1] - th[-2]) / (3 * h)) / den

    # Dirichlet closure with surface value S: flux q = (8 S - 9 thN + thN1)/(3h)
    def dirichlet(self, S):
        h = self.h
        di = self.di.copy(); lo = self.lo.copy(); r = np.zeros(self.N)
        di[-1] += (-9 / (3 * h)) / h
        lo[-1] += (1 / (3 * h)) / h
        r[-1] = (8 * S / (3 * h)) / h
        return di, lo, r

    def flux_dirichlet(self, th, S):
        return (8 * S - 9 * th[-1] + th[-2]) / (3 * self.h)

    def _apply(self, op, th):
        di, lo, r = op
        A = di * th
        A[1:] += lo[1:] * th[:-1]
        A[:-1] += self.up[:-1] * th[1:]
        return A + r

    def _step(self, th, dt, op0, op1, implicit_only=False):
        a = 1.0 if implicit_only else 0.5
        rhs = th + (1 - a) * dt * self._apply(op0, th) + a * dt * op1[2]
        di, lo, _ = op1
        ab = np.zeros((3, self.N))
        ab[0, 1:] = -a * dt * self.up[:-1]
        ab[1, :] = 1 - a * dt * di
        ab[2, :-1] = -a * dt * lo[1:]
        return solve_banded((1, 1), ab, rhs)

    def stage1(self, B1, ts, K1):
        th = np.zeros(self.N)
        tk = ts * (np.arange(K1 + 1) / K1) ** 2
        op = self.robin(B1)
        for k in range(K1):
            dt = tk[k + 1] - tk[k]
            if k < 2:
                for _ in range(2):
                    th = self._step(th, dt / 2, op, op, True)
            else:
                th = self._step(th, dt, op, op)
        return th

    def run_schedule(self, B1, ts, Bfun, tau_end, K1, K2, th0=None, tau=None):
        """Robin with B(tau) after the switch. Returns tau, theta_s, B values.
        tau: optional explicit post-switch time grid (starting at 0)."""
        th = self.stage1(B1, ts, K1) if th0 is None else th0.copy()
        if tau is None:
            tau = tau_end * (np.arange(K2 + 1) / K2) ** 2
        K2 = len(tau) - 1
        Bv = np.array([Bfun(t) for t in tau])
        ths = np.empty(K2 + 1); ths[0] = self.surf_robin(th, B1)
        op0 = self.robin(Bv[0])
        for k in range(K2):
            dt = tau[k + 1] - tau[k]
            op1 = self.robin(Bv[k + 1])
            if k < 2:
                opm = self.robin(Bfun(tau[k] + dt / 2))
                th = self._step(th, dt / 2, op0, opm, True)
                th = self._step(th, dt / 2, opm, op1, True)
            else:
                th = self._step(th, dt, op0, op1)
            op0 = op1
            ths[k + 1] = self.surf_robin(th, Bv[k + 1])
        return tau, ths, Bv

    def run_rate_optimal(self, B1, B2, ts, R, tau_end, K1, K2, tau=None):
        """Exact rate-limited candidate: B = B1 - R tau until theta_s' <= 0, then hold theta_s,
        B = flux/(1-theta_s) until B <= B2, then Robin B2."""
        th = self.stage1(B1, ts, K1)
        if tau is None:
            tau = tau_end * (np.arange(K2 + 1) / K2) ** 2
        K2 = len(tau) - 1
        ths = np.empty(K2 + 1); Bs = np.empty(K2 + 1)
        ths[0] = self.surf_robin(th, B1); Bs[0] = B1
        mode = 'ramp'; S = None; t_a = np.nan; t_end = np.nan
        for k in range(K2):
            dt = tau[k + 1] - tau[k]
            if mode == 'ramp':
                b0, b1 = max(B1 - R * tau[k], B2), max(B1 - R * tau[k + 1], B2)
                imp = k < 2
                if imp:
                    bm = max(B1 - R * (tau[k] + dt / 2), B2)
                    tnew = self._step(th, dt / 2, self.robin(b0), self.robin(bm), True)
                    tnew = self._step(tnew, dt / 2, self.robin(bm), self.robin(b1), True)
                else:
                    tnew = self._step(th, dt, self.robin(b0), self.robin(b1))
                snew = self.surf_robin(tnew, b1)
                if b1 <= B2:
                    mode = 'final'; t_end = tau[k + 1]
                if snew < ths[k] and mode == 'ramp':
                    # constraint reached inside this step: switch to hold at the level of the previous step
                    mode = 'hold'; S = ths[k]; t_a = tau[k]
                    tnew = self._step(th, dt, self.dirichlet(S), self.dirichlet(S), True)
                    snew = S; b1 = self.flux_dirichlet(tnew, S) / (1 - S)
                th = tnew; ths[k + 1] = snew; Bs[k + 1] = b1
            elif mode == 'hold':
                tnew = self._step(th, dt, self.dirichlet(S), self.dirichlet(S), k < 2)
                b1 = self.flux_dirichlet(tnew, S) / (1 - S)
                if b1 <= B2:
                    mode = 'final'; t_end = tau[k + 1]
                    tnew = self._step(th, dt, self.dirichlet(S), self.robin(B2), True)
                    b1 = B2
                    snew = self.surf_robin(tnew, B2)
                else:
                    snew = S
                th = tnew; ths[k + 1] = snew; Bs[k + 1] = b1
            else:
                tnew = self._step(th, dt, self.robin(B2), self.robin(B2))
                th = tnew; ths[k + 1] = self.surf_robin(th, B2); Bs[k + 1] = B2
        return tau, ths, Bs, t_a, t_end


def min_slope(tau, ths, P):
    """minimum discrete surface-temperature rate, normalised by the pre-switch rate P."""
    return float(np.min(np.diff(ths) / np.diff(tau)) / P)


def drawdown(ths):
    run = np.maximum.accumulate(ths)
    return float(np.max(run - ths))


def grid(T, K, tau_end):
    """quadratic levels on [0, 1.5 T] (K steps) then geometric growth to tau_end (K//2 steps)."""
    g1 = 1.5 * T * (np.arange(K + 1) / K) ** 2
    if tau_end <= g1[-1]:
        return g1
    g2 = np.geomspace(g1[-1], tau_end, K // 2 + 1)[1:]
    return np.concatenate([g1, g2])


def min_slope_res(tau, ths, P, tau_res):
    s = np.diff(ths) / np.diff(tau) / P
    m = tau[1:] >= tau_res
    return float(np.min(s[m]))
