"""B-E: FV verification of optimal schedules, ramp families, depression, rate constraint."""
import sys, os, json, time, warnings
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
import numpy as np
from scipy.interpolate import PchipInterpolator
warnings.filterwarnings('ignore')
from optimal import Hold, SHAPES, c_shape, f_rate
from fv_sched import FVS, grid, min_slope_res, drawdown
from switchrobin import Problem
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')


class Case:
    def __init__(self, B1, B2, ts):
        self.B1, self.B2, self.ts = B1, B2, ts
        self.D = B1 - B2
        self.H = Hold(B1, ts); self.P = self.H.P
        self.T = self.H.Tstar(B2)
        tt = np.concatenate([[0], np.geomspace(self.T * 1e-9, self.T, 500)])
        self.ip = PchipInterpolator(np.sqrt(tt), [self.H.BD(t) if t > 0 else B1 for t in tt])
        pr = Problem(B1, B2, ts); self.tinst = pr.tau_star(); self.tc = pr.tau_c(self.tinst)

    def sched(self, fam, T):
        B1, B2, D = self.B1, self.B2, self.D
        if fam == 'optimal':
            c = self.T / T
            return lambda t: max(float(self.ip(np.sqrt(min(c * t, self.T)))), B2)
        if fam == 'instant':
            return lambda t: B2
        g = SHAPES[fam][0]
        return lambda t: B1 - D * float(g(min(t / T, 1.0)))

    def run(self, fam, T, N):
        fv = FVS(N)
        tau_end = max(4 * T, T + 1.0)
        tau = grid(T, 2 * N, tau_end)
        tt, ths, Bv = fv.run_schedule(self.B1, self.ts, self.sched(fam, T), None, N // 2, None, tau=tau)
        return tt, ths, Bv, (3.0 / N) ** 2

    def mslope(self, fam, T, N):
        tt, ths, Bv, tr = self.run(fam, T, N)
        m = min_slope_res(tt, ths, self.P, (5.0 / N) ** 2) + 1e-5      # reversal tolerance 1e-5 P
        if fam == 'sqrt':                                             # exact tau -> 0+ limit
            m = min(m, 1 - self.D * self.H.U0 * np.sqrt(np.pi) / (2 * self.P * np.sqrt(T)))
        return m

    def Tmin(self, fam, N, guess):
        lo, hi = guess / 1.5, guess * 1.5
        while self.mslope(fam, lo, N) >= 0:
            lo /= 1.5
        while self.mslope(fam, hi, N) < 0:
            hi *= 1.5
        for _ in range(16):
            mid = np.sqrt(lo * hi)
            if self.mslope(fam, mid, N) >= 0:
                hi = mid
            else:
                lo = mid
            if hi / lo - 1 < 1e-4:
                break
        return np.sqrt(lo * hi)


def families_run():
    weak = []
    for (B1, ts) in [(0.5, 0.5), (2.0, 0.5)]:
        H = Hold(B1, ts); eps = 0.02 / (B1 + ts ** -0.5)
        weak.append((B1, B1 - eps * H.P / H.U0, ts))
    cases = [(B1, 0.5 * B1, ts) for B1 in [0.5, 2.0, 10.0] for ts in [0.02, 0.1, 0.5]]
    cases += [(2.0, 1.8, 0.1), (2.0, 0.2, 0.1)] + weak
    cs = {n: c_shape(n)[0] for n in SHAPES}
    out = []
    sel = os.environ.get('CASES')
    if sel:
        cases = [cases[int(i)] for i in sel.split(',')]
    for (B1, B2, ts) in cases:
        t0 = time.time()
        C = Case(B1, B2, ts)
        Ns = (1600, 3200) if C.T < 3e-4 else (400, 800)
        d = dict(B1=B1, B2=B2, ts=ts, Tstar=C.T, tau_inst=C.tinst, tc_inst=C.tc,
                 lam_w=(B1 - B2) * C.H.U0 / C.P * (B1 + ts ** -0.5), N=list(Ns))
        for fam in ['optimal', 'sqrt', 'linear', 'exponential', 'cosine']:
            guess = C.T * (1 if fam == 'optimal' else cs[fam] / cs['sqrt'])
            a = C.Tmin(fam, Ns[0], guess); b = C.Tmin(fam, Ns[1], a)
            rich = (4 * b - a) / 3
            d[fam] = dict(T_coarse=a, T_fine=b, T_rich=rich, ratio=rich / C.T)
        # depression at T = T* for each family and instantaneous
        dep = {}
        for fam in ['instant', 'optimal', 'sqrt', 'linear', 'exponential', 'cosine']:
            tt, ths, Bv, tr = C.run(fam, C.T, Ns[1])
            m = tt >= tr
            dep[fam] = drawdown(ths[m])
        d['depression_at_Tstar'] = dep
        out.append(d)
        json.dump(out, open(os.path.join(OUT, 'families_partial.json'), 'w'), default=float)
        print({k: (v if not isinstance(v, dict) else {kk: (round(vv, 5) if isinstance(vv, float) else vv) for kk, vv in v.items()}) for k, v in d.items()}, '%.0fs' % (time.time() - t0), flush=True)
    return out


def depression_curves():
    C = Case(2.0, 1.0, 0.1)
    rs = np.linspace(0.2, 2.0, 19)
    out = dict(T=C.T, ratios=rs.tolist())
    for fam in ['optimal', 'sqrt', 'linear', 'exponential', 'cosine']:
        vals = []
        for r in rs:
            tt, ths, Bv, tr = C.run(fam, r * C.T, 800)
            vals.append(drawdown(ths[tt >= tr]))
        out[fam] = vals
    tt, ths, Bv, tr = C.run('instant', C.T, 800)
    out['instant'] = drawdown(ths[tt >= tr])
    # histories at T = T* for the figure
    hist = {}
    for fam in ['instant', 'optimal', 'sqrt', 'linear', 'exponential', 'cosine']:
        tt, ths, Bv, tr = C.run(fam, C.T, 1600)
        m = tt <= 3 * C.T
        hist[fam] = dict(tau=tt[m].tolist(), theta=ths[m].tolist(), B=Bv[m].tolist())
    out['hist'] = hist
    return out


def rate_run():
    res = []
    for (B1, B2, ts, tag) in [(2.0, 1.0, 0.1, 'baseline'), (0.5, 0.25, 0.5, 'B1=0.5'), (10.0, 5.0, 0.1, 'B1=10')]:
        C = Case(B1, B2, ts)
        for lam in [0.2, 0.4, 0.62, 1.0, 2.0, 5.0, 20.0]:
            R = lam * C.D / C.T
            N = 1600
            fv = FVS(N)
            tau = grid(4 * C.T, 2 * N, 4 * C.T + 1.0)
            tt, ths, Bs, ta, te = fv.run_rate_optimal(B1, B2, ts, R, None, N // 2, None, tau=tau)
            tr = (3.0 / N) ** 2
            m = tt >= tr
            hold = (tt > (ta if np.isfinite(ta) else np.inf)) & (tt <= (te if np.isfinite(te) else 0))
            dB = np.diff(Bs) / np.diff(tt)
            worst_rate = float(np.min(dB[hold[1:]]) / R) if hold.sum() > 2 else -1.0
            res.append(dict(case=tag, B1=B1, B2=B2, ts=ts, lam=lam, R=R, Tstar=C.T, T_R=te, t_switch=ta,
                            ratio=te / C.T, f_weak=f_rate(lam), drawdown=drawdown(ths[m]),
                            min_dBdt_over_R=worst_rate))
            print(res[-1], flush=True)
    return res


def competitors():
    """rate-feasible competitors at the baseline for lambda = 1 and 2."""
    C = Case(2.0, 1.0, 0.1)
    out = []
    for lam in [1.0, 2.0]:
        R = lam * C.D / C.T
        fams = {
            'line_R_then_sqrt': lambda T: (lambda t: max(C.B1 - R * t, C.B1 - C.D * np.sqrt(min(t / T, 1.0)))),
            'line_R_then_optimal': lambda T: (lambda t: max(C.B1 - R * t, max(float(C.ip(np.sqrt(min(t * C.T / T, C.T)))), C.B2))),
            'linear_slower': lambda T: (lambda t: max(C.B1 - (C.D / T) * t, C.B2)),
        }
        for name, mk in fams.items():
            def ms(T):
                fv = FVS(800)
                tau = grid(T, 1600, max(4 * T, T + 1.0))
                tt, ths, Bv = fv.run_schedule(C.B1, C.ts, mk(T), None, 400, None, tau=tau)[:3]
                rate_ok = np.min(np.diff(Bv) / np.diff(tt)) >= -R * 1.001
                return min_slope_res(tt, ths, C.P, (3 / 800) ** 2), rate_ok
            lo, hi = C.T * 0.5, C.T * 5
            # end time of the schedule = max(T, D/R) for the max() constructions; bisection on T
            for _ in range(40):
                mid = np.sqrt(lo * hi)
                s, ok = ms(mid)
                if s >= 0 and ok:
                    hi = mid
                else:
                    lo = mid
                if hi / lo - 1 < 1e-4:
                    break
            T = hi
            end = max(T, C.D / R) if name != 'linear_slower' else T
            out.append(dict(lam=lam, R=R, competitor=name, end_time=end, ratio=end / C.T))
            print(out[-1], flush=True)
    return out


if __name__ == '__main__':
    which = sys.argv[1:]
    if 'fam' in which:
        json.dump(families_run(), open(os.path.join(OUT, 'families.json'), 'w'), default=float)
    if 'dep' in which:
        json.dump(depression_curves(), open(os.path.join(OUT, 'depression.json'), 'w'), default=float)
    if 'rate' in which:
        json.dump(rate_run(), open(os.path.join(OUT, 'rate.json'), 'w'), default=float)
    if 'comp' in which:
        json.dump(competitors(), open(os.path.join(OUT, 'competitors.json'), 'w'), default=float)


def rate_weak():
    res = []
    for (B1, ts) in [(0.5, 0.5), (2.0, 0.5)]:
        H = Hold(B1, ts); eps = 0.02 / (B1 + ts ** -0.5)
        B2 = B1 - eps * H.P / H.U0
        C = Case(B1, B2, ts)
        for lam in [0.4, 0.8, 1.0, 2.0, 5.0]:
            R = lam * C.D / C.T
            N = 3200
            tau = grid(4 * C.T, 2 * N, 4 * C.T + 1.0)
            tt, ths, Bs, ta, te = FVS(N).run_rate_optimal(B1, B2, ts, R, None, N // 2, None, tau=tau)
            tr = (3.0 / N) ** 2
            hold = (tt > (ta if np.isfinite(ta) else np.inf)) & (tt <= (te if np.isfinite(te) else 0))
            dB = np.diff(Bs) / np.diff(tt)
            res.append(dict(case='weak', B1=B1, B2=B2, ts=ts, lam=lam, Tstar=C.T, T_R=te, ratio=te / C.T,
                            f_weak=f_rate(lam), drawdown=drawdown(ths[tt >= tr]),
                            min_dBdt_over_R=float(np.min(dB[hold[1:]]) / R) if hold.sum() > 2 else -1.0))
            print(res[-1], flush=True)
    return res


if __name__ == '__main__' and 'rateweak' in sys.argv[1:]:
    json.dump(rate_weak(), open(os.path.join(OUT, 'rate_weak.json'), 'w'), default=float)
