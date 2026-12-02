"""Task 1 (PLA part) and Task 3: corrected actuator model, local-rate verification, frozen conservative
schedules and their validation on fresh uncertainty samples.

Actuator: the fan is a slew-rate limiter on the effective coefficient, |dh/dt| <= R, driven by a
non-increasing command c(t); the realised coefficient is h = slew_limit(c, R) (common.py).
In v2 the schedule was max(c, h1 - R t, h2), which bounds the *average* rate from t = 0 only and lets
c fall faster than R wherever c lies above that line (cosine, compressed or rescaled schedules).
Here every realised h(t) is produced by the limiter and its local rate is checked on the solver grid.

Run modes:  python pla_amm.py nominal   -> results/pla_nominal.json
            python pla_amm.py derive    -> results/pla_conservative.json (existing 200 samples, seed 7)
            python pla_amm.py validate  -> results/pla_validation.json (fresh samples, seed 20261201)
"""
import json, os, sys, time
from multiprocessing import Pool
from common import *
from scipy.interpolate import PchipInterpolator
import pla
from pla import NOM, scales, exact, run_phys, rebound, rate_candidate, hold_schedule
from optimal import SHAPES

RH, RSLOW = 2.0, 0.1
STRICT, DTH = 1e-4, 0.1
FAMS = ['sqrt', 'exponential', 'cosine', 'linear']
OUT = os.path.join(H, 'results')


class Sched:
    """realised coefficient h(t) = slew_limit(command) on a dense grid, as a callable."""
    def __init__(self, cmd, R, t_end, n=40001):
        self.t = np.linspace(0.0, t_end, n)
        self.c = np.asarray(cmd(self.t), float)
        self.h = slew_limit(self.t, self.c, R)
        self.h2 = self.c[-1]
        k = np.nonzero(self.h <= self.h2 + 1e-9)[0]
        self.t_end = float(self.t[k[0]]) if len(k) else np.inf      # realised duration (h reaches h2)
        self.R = R

    def __call__(self, x):
        return float(np.interp(x, self.t, self.h))


def fam_cmd(p, fam, T):
    g = SHAPES[fam][0]
    return lambda t: p['h2'] + (p['h1'] - p['h2']) * (1.0 - g(np.clip(np.asarray(t, float) / T, 0.0, 1.0)))


_CAND = {}


def cand(L, R, N=800):
    """nominal rate-limited candidate (Dirichlet-hold construction): vectorised physical h(t), end time,
    hold-start time. Same construction as pla.rate_candidate."""
    key = (L, R)
    if key not in _CAND:
        from fv_sched import FVS, grid
        p = dict(NOM); tsc, B1, B2, ts = scales(p, L)
        Rd = R * L / p['k'] * tsc; T0 = exact(p, L)['T']
        tau = grid(6 * T0 + (B1 - B2) / Rd, 2 * N, 6 * T0 + (B1 - B2) / Rd + 0.5)
        tt, ths, Bs, ta, te = FVS(N).run_rate_optimal(B1, B2, ts, Rd, None, N // 2, None, tau=tau)
        ip = PchipInterpolator(tt * tsc, Bs * p['k'] / L)
        end = te * tsc
        f = lambda t: np.maximum(ip(np.clip(np.asarray(t, float), 0, end)), p['h2'])
        _CAND[key] = (f, end, ta * tsc)
    return _CAND[key]


def cand_cmd(p, L, R, s=1.0):
    """candidate command time-scaled by s (s>1 stretch, s<1 compress), mapped to the sample's h1, h2."""
    hR, TR, _ = cand(L, R)
    return lambda t: p['h2'] + (hR(t / s) - NOM['h2']) * (p['h1'] - p['h2']) / (NOM['h1'] - NOM['h2'])


def evaluate(p, L, cmd, R, Tnom, N=800):
    t_end = max(4 * Tnom, Tnom + 600.0)
    S = Sched(cmd, R, t_end)
    t, Ts = run_phys(p, L, S, t_end, N=N)
    hs = np.array([S(x) for x in t])
    return dict(rebound=rebound(t, Ts), duration=S.t_end, local_rate_over_R=local_rate(t, hs) / R,
                local_rate_dense_over_R=local_rate(S.t, S.h) / R)


def tmin(p, L, mk, R, lo, hi, thr, N=800, rel=2e-3):
    """smallest parameter x with rebound(mk(x)) <= thr (mk(x): command, nominal duration ~ x)."""
    ok = lambda x: evaluate(p, L, mk(x), R, x, N)['rebound'] <= thr
    while not ok(hi):
        hi *= 1.4
    while ok(lo) and lo > 1e-3:
        lo /= 1.4
    for _ in range(30):
        m = np.sqrt(lo * hi)
        if ok(m):
            hi = m
        else:
            lo = m
        if hi / lo < 1 + rel:
            break
    return hi


def nominal_one(args):
    L, R = args
    p = dict(NOM); ex = exact(p, L); Ts = ex['Tstar_s']
    hR, TR, ta = cand(L, R)
    res = dict(L=L, R=R, Tstar_s=Ts)
    # candidate as constructed (no limiter): local rate check, then with the limiter (identical if feasible)
    tt = np.linspace(0, 1.5 * TR, 20001); hh = hR(tt)
    res['candidate_raw_local_rate_over_R'] = local_rate(tt, hh) / R
    ev = evaluate(p, L, cand_cmd(p, L, R), R, TR)
    res['near_optimal'] = dict(T_strict=ev['duration'], rebound_at_T=ev['rebound'], local_rate_over_R=ev['local_rate_over_R'],
                               t_hold_start_s=ta, T_construction=TR)
    # measurable version: time compression of the candidate command, then limiter
    sm = tmin(p, L, lambda s: cand_cmd(p, L, R, s), R, 0.3, 1.0, DTH, rel=1e-3) if ev['rebound'] <= DTH else np.nan
    evm = evaluate(p, L, cand_cmd(p, L, R, sm), R, TR * sm)
    res['near_optimal'].update(T_measurable=evm['duration'], compress=sm, local_rate_meas_over_R=evm['local_rate_over_R'])
    for fam in FAMS:
        mk = lambda T, fam=fam: fam_cmd(p, fam, T)
        Tst = tmin(p, L, mk, R, 0.5 * Ts, 3 * Ts, STRICT)
        Tme = tmin(p, L, mk, R, 0.2 * Ts, Tst, DTH)
        e1, e2 = evaluate(p, L, mk(Tst), R, Tst), evaluate(p, L, mk(Tme), R, Tme)
        res[fam] = dict(Tnom_strict=Tst, T_strict=e1['duration'], rebound_strict=e1['rebound'], local_rate_strict=e1['local_rate_over_R'],
                        Tnom_measurable=Tme, T_measurable=e2['duration'], rebound_measurable=e2['rebound'], local_rate_measurable=e2['local_rate_over_R'])
    # v2 implementation for comparison: max(c, h1 - R t, h2) -> local rate of that schedule
    for fam in FAMS:
        Tv2 = res[fam]['Tnom_strict']; c = fam_cmd(p, fam, Tv2)
        hv2 = np.maximum(np.maximum(c(tt * (Tv2 / TR)), p['h1'] - R * tt * (Tv2 / TR)), p['h2'])
        res[fam]['v2_max_form_local_rate_over_R'] = local_rate(tt * (Tv2 / TR), hv2) / R
    # histories for figures (R as given)
    hist = {}
    for name, cmd, Tn in [('instant', lambda t: p['h2'] + 0 * np.asarray(t, float), 1.0), ('near_optimal', cand_cmd(p, L, R), TR),
                          ('linear_at_TR', fam_cmd(p, 'linear', TR), TR), ('exponential_at_TR', fam_cmd(p, 'exponential', TR), TR),
                          ('sqrt_at_TR', fam_cmd(p, 'sqrt', TR), TR)]:
        t_end = max(3 * Ts, 2.5 * TR, 900.0)
        S = Sched(cmd, R, t_end); t, T = run_phys(p, L, S, t_end, N=800)
        j = np.unique(np.linspace(0, len(t) - 1, 700).astype(int))
        hist[name] = dict(t=t[j].tolist(), T=T[j].tolist(), h=[S(x) for x in t[j]], rebound=rebound(t, T))
    res['hist'] = hist
    print('nominal', L, R, {k: (v['T_strict'], v['T_measurable']) for k, v in res.items() if isinstance(v, dict) and 'T_strict' in v}, flush=True)
    return res


def samples(n, seed):
    rng = np.random.default_rng(seed); out = []
    for i in range(n):
        p = dict(NOM)
        p['k'] = rng.uniform(0.11, 0.21)
        rc = NOM['rho'] * NOM['cp'] * rng.uniform(0.9, 1.1); p['cp'] = rc / p['rho']
        p['h1'] = NOM['h1'] * rng.uniform(0.8, 1.2); p['h2'] = NOM['h2'] * rng.uniform(0.75, 1.25)
        out.append(p)
    return out


def corners():
    out = []
    for k in (0.11, 0.21):
        for f in (0.9, 1.1):
            for a in (0.8, 1.2):
                for b in (0.75, 1.25):
                    p = dict(NOM); p['k'] = k; p['cp'] = NOM['cp'] * f; p['h1'] = NOM['h1'] * a; p['h2'] = NOM['h2'] * b
                    out.append(p)
    return out


def derive_one(args):
    """per-sample minimum (measurable) parameter for each schedule, corrected actuator, R = RH."""
    L, i, p, guess = args
    r = dict(i=i)
    hR, TR, _ = cand(L, RH)
    r['near_optimal_stretch'] = tmin(p, L, lambda s: cand_cmd(p, L, RH, s), RH, 0.5, 1.2, DTH, N=400, rel=2e-3)
    for fam in FAMS:
        r[fam] = tmin(p, L, lambda T, fam=fam: fam_cmd(p, fam, T), RH, 0.6 * guess[fam], 1.3 * guess[fam], DTH, N=400, rel=2e-3)
    return r


def validate_one(args):
    L, i, p, frozen = args
    hR, TR, _ = cand(L, RH)
    r = dict(i=i, k=p['k'], rhocp=p['rho'] * p['cp'], h1=p['h1'], h2=p['h2'])
    e = evaluate(p, L, cand_cmd(p, L, RH, frozen['near_optimal_stretch']), RH, TR * frozen['near_optimal_stretch'], N=400)
    r['near_optimal'] = e
    e = evaluate(p, L, cand_cmd(p, L, RH, 1.0), RH, TR, N=400)
    r['near_optimal_nominal'] = e
    for fam in FAMS:
        r[fam] = evaluate(p, L, fam_cmd(p, fam, frozen[fam]), RH, frozen[fam], N=400)
    return r


if __name__ == '__main__':
    mode = sys.argv[1]; t0 = time.time()
    if mode == 'nominal':
        with Pool(2) as pool:
            res = pool.map(nominal_one, [(L, R) for L in (5e-3, 10e-3) for R in (RH, RSLOW)])
        json.dump(res, open(os.path.join(OUT, 'pla_nominal.json'), 'w'), default=float)
    elif mode == 'derive':
        nom = {(round(r['L'] * 1e3), r['R']): r for r in json.load(open(os.path.join(OUT, 'pla_nominal.json')))}
        out = {}
        for L in (5e-3, 10e-3):
            n = nom[(round(L * 1e3), RH)]
            guess = {f: n[f]['Tnom_measurable'] for f in FAMS}
            S = samples(200, 7)
            with Pool(2) as pool:
                rows = pool.map(derive_one, [(L, i, p, guess) for i, p in enumerate(S)])
            frozen = {'near_optimal_stretch': max(r['near_optimal_stretch'] for r in rows)}
            for f in FAMS:
                frozen[f] = max(r[f] for r in rows)
            # round up to the next 1 s / 0.01 stretch: the frozen schedules
            frozen = {k: (np.ceil(v * 100) / 100 if k.startswith('near') else float(np.ceil(v))) for k, v in frozen.items()}
            out['%dmm' % round(L * 1e3)] = dict(rows=rows, frozen=frozen)
            print(L, frozen, '%.0fs' % (time.time() - t0), flush=True)
            json.dump(out, open(os.path.join(OUT, 'pla_conservative.json'), 'w'), default=float)
    elif mode == 'validate':
        cons = json.load(open(os.path.join(OUT, 'pla_conservative.json')))
        nfresh = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
        out = {}
        for L in (5e-3, 10e-3):
            key = '%dmm' % round(L * 1e3); fr = cons[key]['frozen']
            S = samples(nfresh, 20261201); Cn = corners()
            with Pool(2) as pool:
                rows = pool.map(validate_one, [(L, i, p, fr) for i, p in enumerate(S)])
                crow = pool.map(validate_one, [(L, i, p, fr) for i, p in enumerate(Cn)])
            out[key] = dict(frozen=fr, fresh=rows, corners=crow, seed=20261201, n=nfresh)
            print(key, '%.0fs' % (time.time() - t0), flush=True)
            json.dump(out, open(os.path.join(OUT, 'pla_validation.json'), 'w'), default=float)
