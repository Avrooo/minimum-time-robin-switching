"""Phase-3 experiments. Writes CSV/NPZ results into ../results."""
import os, json, time
import numpy as np
from switchrobin import Problem
from fv import FV, char_times

OUT = os.path.join(os.path.dirname(__file__), '..', 'results')
os.makedirs(OUT, exist_ok=True)

B1S = [0.5, 2.0, 10.0]
TSS = [0.02, 0.1, 0.5]


def fit_exponent(x, y):
    x, y = np.asarray(x), np.abs(np.asarray(y))
    m = (y > 0) & np.isfinite(y)
    return float(np.polyfit(np.log(x[m]), np.log(y[m]), 1)[0])


def row(B1, B2, ts):
    pr = Problem(B1, B2, ts)
    t = pr.tau_star(); c = pr.tau_c(t)
    d = dict(B1=B1, B2=B2, ts=ts, U0=pr.U0, P=pr.P, P2=pr.P2, ubar=pr.ubar, a1=pr.a1, m2=pr.m2,
             eps=pr.eps, tstar=t, tc=c, ratio=c / t, dip=pr.dtheta(t))
    d.update({k: float(v) for k, v in pr.pred_small().items()})
    if B2 > 0:
        d.update({k: float(v) for k, v in pr.pred_neumann().items()})
    return d


def small_delta():
    rows, summary = [], []
    fr = np.logspace(-5, -1, 17)
    for B1 in B1S:
        for ts in TSS:
            R = [row(B1, B1 * (1 - r), ts) for r in fr]
            for r_, d in zip(fr, R):
                d['frac'] = float(r_)
            rows += R
            D = np.array([B1 * r for r in fr]); t = np.array([d['tstar'] for d in R])
            e = np.array([d['eps'] for d in R])
            win = (fr >= 1e-4) & (fr <= 1e-2)
            slope = float(np.polyfit(np.log(D[win]), np.log(t[win]), 1)[0])
            err_lead = t / np.array([d['tstar_lead'] for d in R]) - 1
            err_corr = t / np.array([d['tstar_corr'] for d in R]) - 1
            ratio = np.array([d['ratio'] for d in R])
            r2err = ratio - np.array([d['ratio2'] for d in R])
            # exponents fitted on the window where values are above round-off
            summary.append(dict(B1=B1, ts=ts, slope=slope,
                                p_lead=fit_exponent(D[win], err_lead[win]),
                                p_corr=fit_exponent(D[(fr >= 1e-3) & (fr <= 1e-1)], err_corr[(fr >= 1e-3) & (fr <= 1e-1)]),
                                ratio_dev_at_1e3=float(abs(ratio[np.argmin(abs(fr - 1e-3))] - 4)),
                                p_ratio_resid=fit_exponent(e[(fr >= 1e-3) & (fr <= 1e-1)], r2err[(fr >= 1e-3) & (fr <= 1e-1)]),
                                kappa=R[0]['kappa'], eps_at_1e2=float(e[np.argmin(abs(fr - 1e-2))])))
            print('small', summary[-1], flush=True)
    return rows, summary


def neumann():
    rows, summary = [], []
    b2s = np.logspace(-7, -1, 13)
    for B1 in B1S:
        for ts in TSS:
            R = [row(B1, b, ts) for b in b2s]
            rows += R
            t = np.array([d['tstar'] for d in R]); c = np.array([d['tc'] for d in R])
            elog = t - np.array([d['tstar_log'] for d in R])
            etwo = c - np.array([d['tc_two'] for d in R])
            elead = c / np.array([d['tc_lead'] for d in R]) - 1
            summary.append(dict(B1=B1, ts=ts,
                                err_log_at_1e6=float(abs(elog[np.argmin(abs(b2s - 1e-6))])),
                                err_log=list(map(float, elog)),
                                p_two=fit_exponent(b2s[b2s <= 1e-2], etwo[b2s <= 1e-2]),
                                rel_lead_at_1e3=float(abs(elead[np.argmin(abs(b2s - 1e-3))])),
                                L=R[0]['L']))
            print('neumann', {k: v for k, v in summary[-1].items() if k != 'err_log'}, flush=True)
    return rows, summary


def fv_check():
    cases = [(2.0, 1.0, 0.1), (2.0, 1.8, 0.1), (2.0, 0.2, 0.1), (0.5, 0.25, 0.02), (0.5, 0.05, 0.5),
             (10.0, 5.0, 0.02), (10.0, 9.0, 0.1), (10.0, 1.0, 0.5), (2.0, 1.0, 0.02), (0.5, 0.4, 0.1)]
    out = []
    for (B1, B2, ts) in cases:
        pr = Problem(B1, B2, ts); t = pr.tau_star(); c = pr.tau_c(t)
        res = []
        for N in [400, 800, 1600]:
            tau, th = FV(N).run(B1, B2, ts, 1.3 * c, K1=N // 2, K2=2 * N)
            res.append(char_times(tau, th))
        rt = (4 * res[-1][0] - res[-2][0]) / 3; rc = (4 * res[-1][1] - res[-2][1]) / 3
        d = dict(B1=B1, B2=B2, ts=ts, tstar=t, tc=c, fv_tstar_1600=res[-1][0], fv_tc_1600=res[-1][1],
                 fv_tstar_rich=rt, fv_tc_rich=rc, rel_tstar=rt / t - 1, rel_tc=rc / c - 1,
                 rel_tstar_raw=res[-1][0] / t - 1, rel_tc_raw=res[-1][1] / c - 1)
        out.append(d); print('fv', d, flush=True)
    return out


if __name__ == '__main__':
    import sys
    t0 = time.time()
    which = sys.argv[1:] or ['small', 'neumann', 'fv']
    if 'small' in which:
        r, s = small_delta()
        json.dump(dict(rows=r, summary=s), open(os.path.join(OUT, 'small_delta.json'), 'w'), indent=1)
    if 'neumann' in which:
        r, s = neumann()
        json.dump(dict(rows=r, summary=s), open(os.path.join(OUT, 'neumann.json'), 'w'), indent=1)
    if 'fv' in which:
        json.dump(fv_check(), open(os.path.join(OUT, 'fv.json'), 'w'), indent=1)
    print('done in %.1f s' % (time.time() - t0))
