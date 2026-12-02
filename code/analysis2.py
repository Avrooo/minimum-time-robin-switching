"""Post-registration analyses (labelled post hoc in the report): extended small-Delta windows,
error maps, ratio scan for counterexamples, truncation sensitivity, flux (semi-infinite) regime."""
import os, json, sys
import numpy as np
from switchrobin import Problem
from experiments import fit_exponent, B1S, TSS

OUT = os.path.join(os.path.dirname(__file__), '..', 'results')


def safe(B1, B2, ts, M=600):
    pr = Problem(B1, B2, ts, M=M)
    t = pr.tau_star(); c = pr.tau_c(t)
    return pr, t, c


def extended_small():
    """Delta/B1 down to 1e-6 (dip depth hits round-off below); exponents fitted where eta = eps*max(1,B1) in [1e-5, 1e-2]."""
    fr = np.logspace(-6, -1, 21)
    out = []
    for B1 in B1S:
        for ts in TSS:
            rows = []
            for r in fr:
                pr, t, c = safe(B1, B1 * (1 - r), ts)
                ps = pr.pred_small()
                rows.append((r * B1, pr.eps, t, c, ps['tstar_lead'], ps['tstar_corr'], ps['ratio2']))
            a = np.array(rows)
            D, e, t, c, tl, tcor, r2 = a.T
            eta = e * max(1.0, B1)
            w = (eta >= 1e-5) & (eta <= 1e-2)
            w3 = (eta >= 1e-4) & (eta <= 3e-2)
            out.append(dict(B1=B1, ts=ts, n_win=int(w.sum()),
                            slope=float(np.polyfit(np.log(D[w]), np.log(t[w]), 1)[0]),
                            p_lead=fit_exponent(e[w], t[w] / tl[w] - 1),
                            p_corr=fit_exponent(e[w3], t[w3] / tcor[w3] - 1),
                            p_ratio=fit_exponent(e[w3], c[w3] / t[w3] - r2[w3]),
                            dev_ratio_eta1e3=float(np.interp(np.log(1e-3), np.log(eta), np.abs(c / t - 4))),
                            curve=dict(D=D.tolist(), eps=e.tolist(), tstar=t.tolist(), tc=c.tolist(),
                                       lead=tl.tolist(), corr=tcor.tolist(), ratio2=r2.tolist())))
            print({k: v for k, v in out[-1].items() if k != 'curve'}, flush=True)
    return out


def maps():
    """Relative error maps: small-Delta laws over (Delta/B1, ts); Neumann laws over (B2/B1, ts)."""
    res = {}
    tsg = np.logspace(-3, 0, 25)
    frg = np.logspace(-4, -0.0044, 25)          # Delta/B1 up to 0.99
    b2g = np.logspace(-6, -0.0044, 25)          # B2/B1
    for B1 in [0.5, 2.0, 10.0]:
        E1 = np.zeros((len(tsg), len(frg))); E1c = np.zeros_like(E1); ER = np.zeros_like(E1)
        RAT = np.zeros_like(E1)
        E3 = np.zeros((len(tsg), len(b2g))); E4 = np.zeros_like(E3); E4b = np.zeros_like(E3)
        for i, ts in enumerate(tsg):
            for j, r in enumerate(frg):
                pr, t, c = safe(B1, B1 * (1 - r), ts)
                ps = pr.pred_small()
                E1[i, j] = t / ps['tstar_lead'] - 1
                E1c[i, j] = t / ps['tstar_corr'] - 1
                ER[i, j] = c / t / 4 - 1
                RAT[i, j] = c / t
            for j, q in enumerate(b2g):
                pr, t, c = safe(B1, B1 * q, ts)
                pn = pr.pred_neumann()
                E3[i, j] = (t - pn['tstar_log']) / t
                E4[i, j] = c / pn['tc_lead'] - 1
                E4b[i, j] = c / pn['tc_two'] - 1
            print('map', B1, i, flush=True)
        res[str(B1)] = dict(ts=tsg.tolist(), frac=frg.tolist(), b2frac=b2g.tolist(),
                            E_lead=E1.tolist(), E_corr=E1c.tolist(), E_ratio4=ER.tolist(), ratio=RAT.tolist(),
                            E_log=E3.tolist(), E_invB=E4.tolist(), E_invB2=E4b.tolist())
    return res


def ratio_scan():
    """Search for ratio < 4 (would contradict the conjecture ratio >= 4)."""
    worst = []
    fails = []
    for B1 in np.logspace(-2, 2, 13):
        for ts in np.logspace(-3, 0.5, 11):
            for r in [1e-3, 0.01, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99]:
                try:
                    pr, t, c = safe(B1, B1 * (1 - r), ts)
                    worst.append((c / t, B1, ts, r))
                except ValueError:
                    fails.append((B1, ts, r))
    print('unresolved (dip below double-precision resolution):', fails, flush=True)
    worst.sort()
    print('lowest ratios', worst[:5], flush=True)
    return [list(map(float, w)) for w in worst]


def truncation():
    """Sensitivity of tau*, tau_c to the number of modes M (both stages) and to Gauss nodes."""
    cases = [(2.0, 1.0, 0.1), (2.0, 1.98, 0.1), (2.0, 0.002, 0.1), (10.0, 5.0, 0.002), (0.5, 0.25, 0.001)]
    out = []
    for (B1, B2, ts) in cases:
        ref = safe(B1, B2, ts, M=1200)
        for M in [5, 10, 20, 40, 80, 160, 600]:
            pr, t, c = safe(B1, B2, ts, M=M)
            out.append(dict(B1=B1, B2=B2, ts=ts, M=M, tstar=t, tc=c,
                            rel_tstar=t / ref[1] - 1, rel_tc=c / ref[2] - 1))
            print(out[-1], flush=True)
    # quadrature nodes
    pr = Problem(2.0, 1.99, 0.1)
    t_ref = pr.tau_star()
    for n in [5, 10, 20, 40]:
        pr.gx, pr.gw = np.polynomial.legendre.leggauss(n)
        out.append(dict(case='gauss', n=n, rel_tstar=pr.tau_star() / t_ref - 1))
        print(out[-1], flush=True)
    return out


def flux_regime():
    """Semi-infinite constant-flux regime: B1^2 ts << 1, ts << 1:
    tau*/ts = r^2/(1-r^2), tau_c/ts = 4 r^2/(1-r^2)^2, ratio = 4/(1-r^2), r = Delta/B1."""
    out = []
    for (B1, ts) in [(0.1, 1e-3), (0.1, 1e-2), (0.5, 1e-3), (1.0, 1e-2), (2.0, 0.1)]:
        for r in [0.01, 0.1, 0.3, 0.5, 0.7, 0.9]:
            pr, t, c = safe(B1, B1 * (1 - r), ts)
            out.append(dict(B1=B1, ts=ts, r=r, tstar=t, tc=c, ratio=c / t,
                            pred_tstar=ts * r * r / (1 - r * r), pred_tc=ts * 4 * r * r / (1 - r * r) ** 2,
                            pred_ratio=4 / (1 - r * r), B1sqrt_ts=B1 * np.sqrt(ts)))
            print(out[-1], flush=True)
    return out


if __name__ == '__main__':
    which = sys.argv[1:]
    if 'ext' in which:
        json.dump(extended_small(), open(os.path.join(OUT, 'ext_small.json'), 'w'))
    if 'maps' in which:
        json.dump(maps(), open(os.path.join(OUT, 'maps.json'), 'w'))
    if 'scan' in which:
        json.dump(ratio_scan(), open(os.path.join(OUT, 'ratio_scan.json'), 'w'))
    if 'trunc' in which:
        json.dump(truncation(), open(os.path.join(OUT, 'truncation.json'), 'w'), default=float)
    if 'flux' in which:
        json.dump(flux_regime(), open(os.path.join(OUT, 'flux.json'), 'w'), default=float)
