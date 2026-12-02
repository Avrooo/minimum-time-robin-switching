"""Task 2: independent optimal-control benchmark for minimum-time reversal-free convection switching.

Problem (dimensionless):  minimise T  subject to
    u_t = u_xx (0<x<1),  u_x(0)=0,  -u_x(1,t) = B(t) u(1,t),
    B(t) in [B2, B1] on (0,T),  B(t) = B2 for t >= T,  [optionally  dB/dt >= -R],
    u(1,t) non-increasing for all t >= 0   (theta_s = 1 - u(1,t) non-decreasing).
Initial state: u = 1 at -t_s, Robin B1 on (-t_s, 0).

Discretisation (independent of the solver used elsewhere in the paper): cell-centred finite volumes
(N cells), second-order one-sided surface closure  s = (9 u_N - u_{N-1} - 3 h q)/8  with boundary
flux q = -u_x(1), backward (implicit) Euler on graded time levels.

(A) Direct transcription as a linear programme (no rate bound). With the flux q_k as control, the
    constraint B2 s_k <= q_k <= B1 s_k, the dynamics and the monotonicity constraints s_k <= s_{k-1}
    are all linear in (u_k, q_k). For fixed T the problem is a feasibility LP, solved by HiGHS;
    the minimum T is found by bisection. The LP is convex, so for each T the feasibility verdict is
    global (up to solver tolerance); the minimum over T is global provided feasibility is monotone in
    T, which is checked on a grid (not assumed).
(B) Rate-constrained case: the bound dB/dt >= -R is bilinear in (q, s), so the problem is a
    non-convex NLP. It is solved by single shooting with SLSQP (piecewise-linear B on J nodes, free T)
    from several initialisations; results are local optima and are reported as such.
"""
import time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog, minimize
from scipy.linalg import solve_banded


# ---------------------------------------------------------------- discretisation
class Disc:
    def __init__(self, N):
        self.N = N; self.h = 1.0 / N

    def stage1(self, B1, ts, K1=None):
        K1 = K1 or 4 * self.N
        tk = ts * (np.arange(K1 + 1) / K1) ** 2
        u = np.ones(self.N)
        for k in range(K1):
            u = self.step(u, tk[k + 1] - tk[k], B1)
        return u

    def coef(self, B):
        h = self.h; d = 8 + 3 * h * B
        return 9 * B / d, -B / d          # q = c1 u_N + c2 u_{N-1}

    def surf(self, u, B):
        c1, c2 = self.coef(B); h = self.h
        q = c1 * u[-1] + c2 * u[-2]
        return (9 * u[-1] - u[-2] - 3 * h * q) / 8, q

    def step(self, u, dt, B):
        N, h = self.N, self.h; r = dt / h ** 2
        ab = np.zeros((3, N))
        ab[1, :] = 1 + 2 * r; ab[1, 0] = 1 + r; ab[1, -1] = 1 + r
        ab[0, 1:] = -r; ab[2, :-1] = -r
        c1, c2 = self.coef(B)
        ab[1, -1] += dt / h * c1; ab[2, -2] += dt / h * c2
        return solve_banded((1, 1), ab, u)

    def simulate(self, u0, tau, Bk):
        """Bk[k] used on step k-1 -> k (implicit). returns surface values s_0..s_L (s_0 with B=Bk[0])."""
        u = u0.copy(); s = np.empty(len(tau)); s[0] = self.surf(u, Bk[0])[0]
        for k in range(1, len(tau)):
            u = self.step(u, tau[k] - tau[k - 1], Bk[k]); s[k] = self.surf(u, Bk[k])[0]
        return s


def time_grid(T, K, M, post):
    """graded levels on [0,T] (K steps, quadratic) and a geometric post window [T, T+post] (M steps)
    whose first step equals the last transition step."""
    from scipy.optimize import brentq
    g1 = T * (np.arange(K + 1) / K) ** 2
    d0 = g1[-1] - g1[-2]
    if post <= M * d0:
        g2 = T + post * np.arange(1, M + 1) / M
    else:
        f = lambda r: np.log(d0) + M * np.log(r) + np.log1p(-r ** (-M)) - np.log(r - 1) - np.log(post)
        hi = 2.0
        while f(hi) < 0:
            hi *= 2
        r = brentq(f, 1 + 1e-12, hi)
        g2 = T + d0 * (r ** np.arange(1, M + 1) - 1) / (r - 1)
    return np.concatenate([g1, g2]), K


# ---------------------------------------------------------------- (A) LP transcription
def lp_feasible(D, u0, s0, B1, B2, T, K, M, post, return_sol=False, tol=1e-9):
    N, h = D.N, D.h
    tau, Kc = time_grid(T, K, M, post)
    L = len(tau) - 1
    nv = L * (N + 1)
    iu = lambda k, i: (k - 1) * (N + 1) + i          # k = 1..L
    iq = lambda k: (k - 1) * (N + 1) + N
    # equality: dynamics
    rows, cols, vals, beq = [], [], [], []
    r0 = 0
    for k in range(1, L + 1):
        dt = tau[k] - tau[k - 1]; r = dt / h ** 2          # rows scaled by dt (well-conditioned LP)
        for i in range(N):
            diag = 1.0 + (r if i in (0, N - 1) else 2 * r)
            rows += [r0 + i]; cols += [iu(k, i)]; vals += [diag]
            if i > 0:
                rows += [r0 + i]; cols += [iu(k, i - 1)]; vals += [-r]
            if i < N - 1:
                rows += [r0 + i]; cols += [iu(k, i + 1)]; vals += [-r]
            if k > 1:
                rows += [r0 + i]; cols += [iu(k - 1, i)]; vals += [-1.0]
                beq.append(0.0)
            else:
                beq.append(u0[i])
        rows += [r0 + N - 1]; cols += [iq(k)]; vals += [dt / h]     # + q dt/h in cell N
        r0 += N
    # equality: post window Robin B2:  q - B2 s = 0,  s = (9u_N - u_{N-1} - 3h q)/8
    for k in range(Kc + 1, L + 1):
        rows += [r0, r0, r0]; cols += [iq(k), iu(k, N - 1), iu(k, N - 2)]
        vals += [1 + B2 * 3 * h / 8, -B2 * 9 / 8, B2 / 8]; beq.append(0.0); r0 += 1
    Aeq = sp.csr_matrix((vals, (rows, cols)), shape=(r0, nv))
    # inequalities
    rows, cols, vals, bub = [], [], [], []
    r1 = 0
    def srow(k, coef, row):
        rows.extend([row, row, row]); cols.extend([iu(k, N - 1), iu(k, N - 2), iq(k)])
        vals.extend([coef * 9 / 8, -coef / 8, -coef * 3 * h / 8])
    for k in range(1, Kc + 1):
        # B2 s - q <= 0
        srow(k, B2, r1); rows.append(r1); cols.append(iq(k)); vals.append(-1.0); bub.append(0.0); r1 += 1
        # q - B1 s <= 0
        srow(k, -B1, r1); rows.append(r1); cols.append(iq(k)); vals.append(1.0); bub.append(0.0); r1 += 1
    for k in range(1, L + 1):
        # s_k - s_{k-1} <= 0
        srow(k, 1.0, r1)
        if k > 1:
            srow(k - 1, -1.0, r1); bub.append(0.0)
        else:
            bub.append(s0)
        r1 += 1
    Aub = sp.csr_matrix((vals, (rows, cols)), shape=(r1, nv))
    c = np.zeros(nv)
    for k in range(1, Kc + 1):
        c[iq(k)] = tau[k] - tau[k - 1]          # least heat removed during the transition
    res = linprog(c, A_ub=Aub, b_ub=np.array(bub), A_eq=Aeq, b_eq=np.array(beq), bounds=(None, None),
                  method='highs', options=dict(primal_feasibility_tolerance=tol, dual_feasibility_tolerance=tol))
    if res.status not in (0, 2):
        raise RuntimeError('HiGHS status %d: %s' % (res.status, res.message))
    ok = res.status == 0
    if not return_sol:
        return ok
    if not ok:
        return ok, None
    x = res.x
    U = x.reshape(L, N + 1)[:, :N]; q = x.reshape(L, N + 1)[:, N]
    s = (9 * U[:, -1] - U[:, -2] - 3 * h * q) / 8
    B = q / s
    # residuals
    req = float(np.max(np.abs(Aeq @ x - np.array(beq)))) if Aeq.shape[0] else 0.0
    rub = float(max(0.0, np.max(Aub @ x - np.array(bub))))
    return ok, dict(tau=tau, K=Kc, s=np.concatenate([[s0], s]), B=np.concatenate([[B1], B]), q=q,
                    res_dyn=req, res_ineq=rub, nvar=nv, ncon=Aeq.shape[0] + Aub.shape[0])


def lp_min_time(B1, B2, ts, N, K, M=None, post=None, T_lo=1e-4, T_hi=None, rtol=2e-4, scan=True):
    t0 = time.time()
    D = Disc(N); u0 = D.stage1(B1, ts); s0 = D.surf(u0, B1)[0]
    M = M or max(K // 2, 40)
    post_f = (lambda T: post) if post is not None else (lambda T: 3 * T + 1.0)
    hi = T_hi or 1.0
    nlp = 0
    while not lp_feasible(D, u0, s0, B1, B2, hi, K, M, post_f(hi)):
        hi *= 2; nlp += 1
    lo = T_lo
    while lo < hi and lp_feasible(D, u0, s0, B1, B2, lo, K, M, post_f(lo)):
        lo /= 2; nlp += 1
    while hi / lo > 1 + rtol:
        m = np.sqrt(lo * hi); nlp += 1
        if lp_feasible(D, u0, s0, B1, B2, m, K, M, post_f(m)):
            hi = m
        else:
            lo = m
    ok, sol = lp_feasible(D, u0, s0, B1, B2, hi, K, M, post_f(hi), return_sol=True); nlp += 1
    out = dict(T=hi, T_lo=lo, n_lp=nlp, cpu_s=time.time() - t0, res_dyn=sol['res_dyn'], res_ineq=sol['res_ineq'],
               nvar=sol['nvar'], ncon=sol['ncon'], tau=sol['tau'].tolist(), B=sol['B'].tolist(), s=sol['s'].tolist(), Kc=sol['K'])
    if scan:   # monotonicity of feasibility in T (necessary for the bisection to return the global minimum)
        grid = hi * np.array([0.9, 0.97, 0.995, 1.005, 1.03, 1.1, 1.5, 2.0])
        out['scan'] = [(float(g), bool(lp_feasible(D, u0, s0, B1, B2, g, K, M, post_f(g)))) for g in grid]
        out['scan_monotone'] = all((not f) for g, f in out['scan'] if g < lo) and all(f for g, f in out['scan'] if g >= hi)
    return out


# ---------------------------------------------------------------- (B) NLP, single shooting, rate bound
class ShootingNLP:
    def __init__(self, B1, B2, ts, R, N=100, J=24, K=120, M=60, post=None, Tsc=1.0):
        self.B1, self.B2, self.R = B1, B2, R
        self.Tsc = Tsc                      # decision variable z[0] = T / Tsc (scaling)
        self.D = Disc(N); self.u0 = self.D.stage1(B1, ts); self.J, self.K, self.M = J, K, M
        self.post = post
        self.nsim = 0

    def unpack(self, z):
        T = z[0] * self.Tsc; Bn = np.concatenate([[self.B1], z[1:], [self.B2]])     # J+1 nodes, end fixed at B2
        return T, Bn

    def sched(self, T, Bn):
        nodes = np.linspace(0, T, self.J + 1)
        return lambda t: np.interp(t, nodes, Bn, right=self.B2)

    def run(self, z):
        T, Bn = self.unpack(z)
        post = self.post if self.post is not None else 3 * T + 1.0
        tau, _ = time_grid(T, self.K, self.M, post)
        f = self.sched(T, Bn); Bk = f(tau); Bk[0] = self.B1
        self.nsim += 1
        return tau, self.D.simulate(self.u0, tau, Bk), Bk

    def cons_mono(self, z):
        tau, s, _ = self.run(z)
        return (s[:-1] - s[1:]) * 1e3            # >= 0  (scaled)

    def cons_rate(self, z):
        T, Bn = self.unpack(z)
        return (np.diff(Bn) + self.R * T / self.J) # >= 0

    def solve(self, z0, maxiter=300):
        t0 = time.time(); self.nsim = 0
        lb = [1e-3] + [self.B2] * (self.J - 1); ub = [1e3] + [self.B1] * (self.J - 1)
        cons = [dict(type='ineq', fun=self.cons_mono), dict(type='ineq', fun=self.cons_rate)]
        res = minimize(lambda z: z[0], z0, jac=lambda z: np.eye(len(z))[0], method='SLSQP', bounds=list(zip(lb, ub)),
                       constraints=cons, options=dict(maxiter=maxiter, ftol=1e-10))
        z = res.x
        mono = self.cons_mono(z) / 1e3; rate = self.cons_rate(z)
        T, Bn = self.unpack(z)
        return dict(T=float(T), success=bool(res.success), message=res.message, nit=int(res.nit), nsim=self.nsim,
                    cpu_s=time.time() - t0, viol_mono=float(max(0.0, -mono.min())), viol_rate_over_R=float(max(0.0, -rate.min()) / (self.R * T / self.J)),
                    Bn=Bn.tolist())

    def init(self, kind, T0, rng=None):
        y = np.linspace(0, 1, self.J + 1)[1:-1]
        g = {'linear': y, 'sqrt': np.sqrt(y), 'exponential': (1 - np.exp(-3 * y)) / (1 - np.exp(-3)),
             'cosine': 0.5 * (1 - np.cos(np.pi * y))}
        if kind in g:
            Bn = self.B1 - (self.B1 - self.B2) * g[kind]
        elif kind == 'random':
            Bn = np.sort(rng.uniform(self.B2, self.B1, self.J - 1))[::-1]
        # enforce the rate bound in the initial guess (slew limiter on the nodes)
        dt = T0 / self.J; full = np.concatenate([[self.B1], Bn])
        for j in range(1, len(full)):
            full[j] = max(full[j], full[j - 1] - self.R * dt)
        return np.concatenate([[T0 / self.Tsc], np.clip(full[1:], self.B2, self.B1)])

    def init_from(self, tt, Bs, T0):
        nodes = np.linspace(0, T0, self.J + 1)[1:-1]
        return np.concatenate([[T0 / self.Tsc], np.clip(np.interp(nodes, tt, Bs), self.B2, self.B1)])


# ---------------------------------------------------------------- (A') condensed LP (states eliminated)
def _neumann_step(D, u, dt):
    N, h = D.N, D.h; r = dt / h ** 2
    ab = np.zeros((3, N)); ab[1, :] = 1 + 2 * r; ab[1, 0] = 1 + r; ab[1, -1] = 1 + r
    ab[0, 1:] = -r; ab[2, :-1] = -r
    return solve_banded((1, 1), ab, u), ab


def lp_condensed(D, u0, s0, B1, B2, T, K, M, post, return_sol=False, tol=1e-10):
    """Same discrete problem as lp_feasible, with the states eliminated: s = a + G q (G lower triangular).
    Exact elimination; better conditioned for HiGHS (the sparse simultaneous form hits HiGHS status 4)."""
    N, h = D.N, D.h
    tau, Kc = time_grid(T, K, M, post)
    L = len(tau) - 1
    dts = np.diff(tau)
    abs_ = []
    for dt in dts:
        r = dt / h ** 2
        ab = np.zeros((3, N)); ab[1, :] = 1 + 2 * r; ab[1, 0] = 1 + r; ab[1, -1] = 1 + r
        ab[0, 1:] = -r; ab[2, :-1] = -r; abs_.append(ab)
    w = lambda u: (9 * u[-1] - u[-2]) / 8
    a = np.empty(L); u = u0.copy()
    for k in range(L):
        u = solve_banded((1, 1), abs_[k], u); a[k] = w(u)
    G = np.zeros((L, L))
    for j in range(L):
        e = np.zeros(N); e[-1] = -dts[j] / h
        u = solve_banded((1, 1), abs_[j], e); G[j, j] = w(u) - 3 * h / 8
        for k in range(j + 1, L):
            u = solve_banded((1, 1), abs_[k], u); G[k, j] = w(u)
    I = np.eye(L)
    Aub = [B2 * G[:Kc] - I[:Kc], -B1 * G[:Kc] + I[:Kc]]
    bub = [-B2 * a[:Kc], B1 * a[:Kc]]
    Dm = G.copy(); Dm[1:] -= G[:-1]; dm = a.copy(); dm[1:] -= a[:-1]; dm[0] -= s0
    Aub.append(Dm); bub.append(-dm)
    Aeq = I[Kc:] - B2 * G[Kc:]; beq = B2 * a[Kc:]
    Aub = np.vstack(Aub); bub = np.concatenate(bub)
    c = np.zeros(L); c[:Kc] = dts[:Kc]
    res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=(None, None), method='highs',
                  options=dict(primal_feasibility_tolerance=tol, dual_feasibility_tolerance=tol))
    if res.status not in (0, 2):
        raise RuntimeError('HiGHS status %d: %s' % (res.status, res.message))
    ok = res.status == 0
    if not return_sol:
        return ok
    if not ok:
        return ok, None
    q = res.x; s = a + G @ q; B = q / s
    req = float(np.max(np.abs(Aeq @ q - beq))) if Aeq.shape[0] else 0.0
    rub = float(max(0.0, np.max(Aub @ q - bub)))
    # independent re-simulation of the recovered coefficient through the forward solver (dynamics residual)
    s_sim = D.simulate(u0, tau, np.concatenate([[B1], B]))
    return ok, dict(tau=tau, K=Kc, s=np.concatenate([[s0], s]), B=np.concatenate([[B1], B]), q=q,
                    res_eq=req, res_ineq=rub, res_resim=float(np.max(np.abs(s_sim[1:] - s))),
                    resim_decrease=float(np.max(np.maximum.accumulate(-s_sim) + s_sim)) if False else drawdown_s(s_sim),
                    nvar=L, ncon=Aub.shape[0] + Aeq.shape[0])


def drawdown_s(s):
    """largest increase of the surface value u_s above its running minimum (= decrease of theta_s)."""
    run = np.minimum.accumulate(s)
    return float(np.max(s - run))


def lp_min_time_c(B1, B2, ts, N, K, M=None, post=None, rtol=2e-4, scan=True, T_hi=1.0):
    t0 = time.time()
    D = Disc(N); u0 = D.stage1(B1, ts); s0 = D.surf(u0, B1)[0]
    M = M or max(K // 2, 40)
    post_f = (lambda T: post) if post is not None else (lambda T: 3 * T + 1.0)
    F = lambda T: lp_condensed(D, u0, s0, B1, B2, T, K, M, post_f(T))
    hi = T_hi; nlp = 1
    while not F(hi):
        hi *= 2; nlp += 1
    lo = hi / 2; nlp += 1
    while F(lo):
        hi = lo; lo /= 2; nlp += 1
    while hi / lo > 1 + rtol:
        m = np.sqrt(lo * hi); nlp += 1
        if F(m):
            hi = m
        else:
            lo = m
    ok, sol = lp_condensed(D, u0, s0, B1, B2, hi, K, M, post_f(hi), return_sol=True); nlp += 1
    out = dict(T=hi, T_lo=lo, n_lp=nlp, cpu_s=time.time() - t0, res_eq=sol['res_eq'], res_ineq=sol['res_ineq'],
               res_resim=sol['res_resim'], resim_decrease=sol['resim_decrease'], nvar=sol['nvar'], ncon=sol['ncon'],
               tau=sol['tau'].tolist(), B=sol['B'].tolist(), s=sol['s'].tolist(), Kc=sol['K'])
    if scan:
        grid = hi * np.array([0.5, 0.9, 0.99, 1.01, 1.1, 1.5, 2.0, 4.0])
        out['scan'] = [(float(g), bool(F(g))) for g in grid]
        out['scan_monotone'] = all((g >= hi) == f for g, f in out['scan'])
    return out
