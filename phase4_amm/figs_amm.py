"""Figures for the AMM manuscript (A-G new; consolidated versions of earlier figures).

python figs_amm.py A B C D ...   (subset)   |   python figs_amm.py all
"""
import json, os, sys, time
from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.colors import LogNorm
import figures_switching as FS
from figures_switching import C, INK, INK2, GRID, FAM, LAB
from optimal import Hold, SHAPES, c_shape, f_rate, phi_rate
from switchrobin import Problem
from fv_sched import FVS, grid

RS = os.path.join(H, 'results'); R2 = os.path.join(W, 'phase2_switching', 'results'); R3 = os.path.join(W, 'phase3_revision', 'results')
FIG = os.path.join(H, 'figures'); os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({'font.size': 8.5, 'axes.titlesize': 8.5, 'legend.fontsize': 6.8})


def save(fig, n):
    fig.savefig(os.path.join(FIG, n + '.png'), bbox_inches='tight', dpi=300)
    fig.savefig(os.path.join(FIG, n + '.pdf'), bbox_inches='tight')
    plt.close(fig)


def title(ax, s):
    ax.set_title(s, fontsize=8.5, loc='left')


# ------------------------------------------------------------------ A: model
def figA():
    fig = plt.figure(figsize=(7.4, 3.0))
    a = fig.add_axes([0.0, 0.0, 0.47, 1.0]); a.set_xlim(0, 10); a.set_ylim(0, 6); a.axis('off')
    a.add_patch(Rectangle((2.2, 1.0), 4.4, 3.6, fc='#f3e9dc', ec=INK, lw=1.0))
    for y in np.linspace(1.05, 4.5, 15):
        a.plot([1.75, 2.2], [y - 0.25, y], color=INK2, lw=0.6)
    a.plot([2.2, 2.2], [1.0, 4.6], color=INK, lw=2.2)
    a.text(0.75, 0.2, 'insulated\n(symmetry)', ha='left', fontsize=6.8, color=INK2)
    a.text(1.95, 0.55, r'$x=0$', ha='center', fontsize=8); a.text(6.6, 0.55, r'$x=\ell$', ha='center', fontsize=8)
    a.text(4.4, 2.8, r'$\rho c\,T_t = k\,T_{xx}$', ha='center', fontsize=10)
    a.text(4.4, 2.0, r'$T(x,0)=T_0$', ha='center', fontsize=8.5, color=INK2)
    a.text(1.35, 2.8, r'$T_x=0$', ha='center', fontsize=8.5, rotation=90, va='center')
    for y in (1.7, 2.8, 3.9):
        a.add_patch(FancyArrowPatch((6.7, y), (8.0, y), arrowstyle='-|>', mutation_scale=10, color=C[0], lw=1.3))
    a.text(8.2, 2.8, r'$-kT_x=h(t)\,(T-T_\infty)$', fontsize=8.5, va='center', rotation=90, ha='center')
    a.text(9.25, 2.8, r'fluid at $T_\infty$', fontsize=7.2, va='center', rotation=90, ha='center', color=INK2)
    a.text(4.4, 5.6, '(a) slab, half-thickness $\\ell$, convective surface', ha='center', fontsize=8.5)
    b = fig.add_axes([0.56, 0.17, 0.42, 0.68])
    t = np.linspace(-1.0, 3.0, 800); ts0, T = 0.0, 1.3
    h = np.where(t < 0, 1.0, np.where(t < T, 1 - 0.8 * np.sqrt(np.clip(t / T, 0, 1)), 0.2))
    b.plot(t, h, color=FAM['optimal'], lw=2, label='admissible transition')
    b.plot(t, np.where(t < 0, 1.0, 0.2), color=INK, lw=1.0, ls='--', label='abrupt switch')
    b.axvspan(0, T, color=GRID, alpha=0.6, lw=0)
    b.set_xticks([-1, 0, T]); b.set_xticklabels([r'$0$', r'$t_s$', r'$t_s+T$'])
    b.set_yticks([0.2, 1.0]); b.set_yticklabels([r'$h_2$', r'$h_1$'])
    b.set_ylim(0, 1.15); b.set_xlim(-1, 3)
    b.text(T / 2, 0.08, 'transition\n(duration $T$)', ha='center', fontsize=7, color=INK2)
    b.set_xlabel('time'); b.set_ylabel('convection coefficient $h(t)$')
    title(b, '(b) control: $h$ lowered from $h_1$ to $h_2$')
    b.legend(loc='upper right')
    b.text(1.55, 0.62, r'constraint: $T_s(t)$ monotone' + '\n' + r'(no reversal), $|\dot h|\leq R$', fontsize=7.2, color=INK)
    save(fig, 'figA_model')


# ------------------------------------------------------------------ B: mechanism (profiles)
def profiles(B1, B2, ts, mode, taus, N=400):
    fv = FVS(N); th = fv.stage1(B1, ts, N); Hh = Hold(B1, ts); T = Hh.Tstar(B2)
    tg = np.unique(np.concatenate([grid(T, 2 * N, max(taus) * 1.01), taus]))
    S0 = fv.surf_robin(th, B1)
    prof = {0.0: th.copy()}; surf = [(0.0, S0)]; flux = [(0.0, B1 * (1 - S0))]
    op0 = fv.robin(B1)
    for k in range(len(tg) - 1):
        dt = tg[k + 1] - tg[k]; t1 = tg[k + 1]
        if mode == 'abrupt' or t1 > T:
            op1 = fv.robin(B2); Bc = B2
            th = fv._step(th, dt, op1, op1, k < 2 or (mode != 'abrupt' and tg[k] <= T))
            s = fv.surf_robin(th, Bc); q = Bc * (1 - s)
        else:
            op1 = fv.dirichlet(S0)
            th = fv._step(th, dt, op1, op1, True); s = S0; q = fv.flux_dirichlet(th, S0)
        surf.append((t1, s)); flux.append((t1, q))
        for tt in taus:
            if abs(t1 - tt) < 1e-12:
                prof[tt] = th.copy()
    x = (np.arange(N) + 0.5) / N
    return x, prof, np.array(surf), np.array(flux), T


def figB():
    B1, B2, ts = 2.0, 1.0, 0.1
    pr = Problem(B1, B2, ts); ti = pr.tau_star(); tc = pr.tau_c(ti)
    taus = [0.0, 0.25 * ti, ti, 3 * ti, tc]
    xa, pa, sa, fa, T = profiles(B1, B2, ts, 'abrupt', taus)
    xo, po, so, fo, _ = profiles(B1, B2, ts, 'optimal', taus + [T])
    fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.75))
    cols = [INK, C[0], C[1], C[2], C[4], C[6]]
    labs = [r'$\tau=0$', r'$\tau=\tau^*_{\rm inst}/4$', r'$\tau=\tau^*_{\rm inst}$', r'$\tau=3\tau^*_{\rm inst}$', r'$\tau=\tau_{c,\rm inst}$']
    for k, tt in enumerate(taus):
        ax[0].plot(xa, pa[tt], color=cols[k], lw=1.3, label=labs[k])
    title(ax[0], '(a) abrupt switch: profiles $\\theta(x,\\tau)$')
    ax[0].set_xlabel('$x$'); ax[0].set_ylabel(r'$\theta=(T_0-T)/(T_0-T_\infty)$'); ax[0].legend(loc='upper left', fontsize=6.3)
    ax[0].set_xlim(0.6, 1.0)
    for k, tt in enumerate(taus + [T]):
        ax[1].plot(xo, po[tt], color=cols[k], lw=1.3, label=(labs + [r'$\tau=T^*$'])[k])
    title(ax[1], '(b) optimal schedule: surface held')
    ax[1].set_xlabel('$x$'); ax[1].legend(loc='upper left', fontsize=6.3); ax[1].set_xlim(0.6, 1.0)
    l1, = ax[2].plot(sa[:, 0], sa[:, 1], color=INK, ls='--', lw=1.2, label=r'$\theta_s$, abrupt')
    l2, = ax[2].plot(so[:, 0], so[:, 1], color=FAM['optimal'], lw=2, label=r'$\theta_s$, optimal')
    a2 = ax[2].twinx()
    l3, = a2.plot(fa[:, 0], fa[:, 1], color=INK2, ls='--', lw=0.9, label='flux, abrupt')
    l4, = a2.plot(fo[:, 0], fo[:, 1], color=C[1], lw=1.2, label='flux, optimal')
    a2.set_ylabel('surface flux $B(\\tau)(1-\\theta_s)$', color=C[1])
    a2.spines['right'].set_visible(True)
    ax[2].axvline(T, color=INK2, lw=0.7, ls=':'); ax[2].text(T, ax[2].get_ylim()[0], r' $T^*$', fontsize=7, va='bottom')
    ax[2].set_xlim(0, max(taus)); ax[2].set_xlabel(r'$\tau=t-t_s$'); ax[2].set_ylabel(r'surface $\theta_s$')
    title(ax[2], '(c) surface state and flux'); ax[2].legend(handles=[l1, l2, l3, l4], loc='upper center', fontsize=6.0, ncol=2)
    ax[2].set_ylim(ax[2].get_ylim()[0], ax[2].get_ylim()[1] + 0.02)
    fig.tight_layout(); save(fig, 'figB_mechanism')
    return dict(ti=ti, tc=tc, T=T)


# ------------------------------------------------------------------ C: theorem
def figC():
    B1, ts = 2.0, 0.1; Hh = Hold(B1, ts)
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
    tau = np.geomspace(1e-5, 0.6, 600)
    BD = np.array([Hh.BD(t) for t in tau])
    a = ax[0]
    a.fill_between(tau, 0, BD, color='#efc0c0', lw=0, label='forbidden: $B<B_D$ (reversal)')
    a.plot(tau, BD, color=INK, lw=1.4, label='$B_D(\\tau)$: hold coefficient')
    B2 = 1.0; T = Hh.Tstar(B2)
    a.axhline(B2, color=INK2, lw=0.8, ls=':')
    a.plot(tau, np.maximum(BD, B2), color=FAM['optimal'], lw=2.4, label='optimum $\\max(B_D,B_2)$', zorder=3)
    lin = np.where(tau < T, B1 - (B1 - B2) * tau / T, B2)
    a.plot(tau, lin, color=FAM['linear'], lw=1.2, label='linear ramp, duration $T^*$')
    a.plot([T], [B2], 'o', color=FAM['optimal'], ms=5, zorder=4)
    a.annotate(r'$T^*$: $B_D(T^*)=B_2$', (T, B2), (T * 0.04, 0.45), fontsize=7.2, arrowprops=dict(arrowstyle='-', color=INK2, lw=0.6))
    a.set_xscale('log'); a.set_ylim(0, 2.1); a.set_xlim(1e-5, 0.6)
    a.set_xlabel(r'$\tau=t-t_s$'); a.set_ylabel('Biot number $B(\\tau)$')
    title(a, '(a) necessary bound $B\\geq B_D$ and optimum ($B_1=2$, $t_s=0.1$)'); a.legend(loc='lower left', fontsize=6.3)
    b = ax[1]
    q = np.linspace(0.02, 0.98, 60)
    for k, t_s in enumerate([0.02, 0.1, 0.5]):
        Hk = Hold(B1, t_s)
        Ts = np.array([Hk.Tstar(B1 * x) for x in q])
        b.semilogy(q, Ts, color=C[k], lw=1.6, label='$t_s=%g$' % t_s)
        if k == 1:
            b.fill_between(q, 1e-4, Ts, color='#f6d6d6', lw=0)
    b.text(0.25, 3e-3, 'no reversal-free\nschedule exists', fontsize=7, color='#a23b3b')
    b.text(0.3, 1.6, 'admissible durations $T\\geq T^*$ (above curve)', fontsize=6.8, color=INK2)
    b.set_xlabel('$B_2/B_1$'); b.set_ylabel('minimum duration $T^*$'); b.set_ylim(1e-4, 3)
    title(b, '(b) speed limit $T^*(B_2)$, $B_1=2$'); b.legend(loc='lower left')
    fig.tight_layout(); save(fig, 'figC_theorem')


# ------------------------------------------------------------------ D: regime maps
def figD(n1=34, n2=34):
    cache = os.path.join(RS, 'regime_map.json')
    if os.path.exists(cache):
        M = json.load(open(cache))
    else:
        B1s = np.geomspace(0.05, 50, n1); qs = np.linspace(0.02, 0.98, n2); M = dict(B1=B1s.tolist(), q=qs.tolist(), maps={})
        for ts in (0.1,):
            Rm = np.full((n2, n1), np.nan); Rw = np.full((n2, n1), np.nan); Rn = np.full((n2, n1), np.nan); Tm = np.full((n2, n1), np.nan)
            for i, B1 in enumerate(B1s):
                Hh = Hold(B1, ts)
                for j, q in enumerate(qs):
                    try:
                        T = Hh.Tstar(B1 * q); ti = Problem(B1, B1 * q, ts).tau_star()
                        Tm[j, i] = T; Rm[j, i] = T / ti
                        Rw[j, i] = abs(Hh.weak(B1 * q)['T_weak'] / T - 1)
                        Rn[j, i] = abs(Hh.neumann(B1 * q) / T - 1)
                    except Exception:
                        pass
            M['maps'][str(ts)] = dict(ratio=Rm.tolist(), err_weak=Rw.tolist(), err_neu=Rn.tolist(), T=Tm.tolist())
            print('map', ts, flush=True)
        json.dump(M, open(cache, 'w'))
    B1s, qs = np.array(M['B1']), np.array(M['q'])
    sw = json.load(open(os.path.join(R2, 'speed_limit_sweep.json')))
    fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.9), gridspec_kw=dict(width_ratios=[1, 1.08, 1.08]))
    for k, r in enumerate(sw):
        ax[0].semilogx(1 - np.array(r['q']), r['ratio'], color=C[k % 8], lw=1.0, alpha=0.9)
    ax[0].axhline(np.pi ** 2 / 4, color=INK, ls='--', lw=0.8); ax[0].text(3e-4, np.pi ** 2 / 4 - 0.75, r'weak limit $\pi^2/4$', fontsize=6.8)
    ax[0].axhline(4, color=INK2, ls=':', lw=0.8); ax[0].text(3e-4, 4.15, 'near-insulation limit 4', fontsize=6.8)
    ax[0].set_xlabel(r'$1-B_2/B_1$'); ax[0].set_ylabel(r'$T^*/\tau^*_{\rm inst}$'); ax[0].set_ylim(0, 11)
    title(ax[0], '(a) collapse, all $(B_1,t_s)$ sampled')
    m = M['maps']['0.1']
    im = ax[1].pcolormesh(B1s, qs, np.array(m['ratio']), cmap='viridis', shading='auto', vmin=2, vmax=8)
    cs = ax[1].contour(B1s, qs, np.array(m['ratio']), levels=[2.6, 3, 4, 5], colors='white', linewidths=0.6)
    ax[1].clabel(cs, fontsize=5.5, fmt='%g')
    ax[1].set_xscale('log'); ax[1].set_xlabel('$B_1$'); ax[1].set_ylabel('$B_2/B_1$')
    fig.colorbar(im, ax=ax[1], label=r'$T^*/\tau^*_{\rm inst}$', fraction=0.05, pad=0.02)
    title(ax[1], '(b) $T^*/\\tau^*_{\\rm inst}$ at $t_s=0.1$')
    ew = np.array(m['err_weak']); en = np.array(m['err_neu'])
    # connected regimes: weak law valid from B2/B1 -> 1 downwards, near-insulation law from B2/B1 -> 0 upwards
    reg = np.full(ew.shape, 2.0)
    for i in range(ew.shape[1]):
        bad = np.nonzero(~(ew[:, i] < 0.1))[0]; top = bad.max() + 1 if len(bad) else 0
        reg[top:, i] = 0.0
        badn = np.nonzero(~(en[:, i] < 0.1))[0]; bot = badn.min() if len(badn) else ew.shape[0]
        reg[:bot, i] = np.where(reg[:bot, i] == 0.0, 0.0, 1.0)
    from matplotlib.colors import ListedColormap
    ax[2].pcolormesh(B1s, qs, reg, cmap=ListedColormap([C[0], C[3], '#d9d9d9']), shading='auto', vmin=-0.5, vmax=2.5)

    ax[2].set_xscale('log'); ax[2].set_xlabel('$B_1$'); ax[2].set_ylabel('$B_2/B_1$')
    ax[2].text(0.07, 0.9, 'weak law\nwithin 10%', fontsize=6.6, color='white', va='top')
    ax[2].text(0.07, 0.1, 'near-insulation\nlaw within 10%', fontsize=6.6, color=INK)
    ax[2].text(3, 0.45, 'intermediate:\nexact $T^*$\nneeded', fontsize=6.6, color=INK)
    title(ax[2], '(c) asymptotic laws within 10%, $t_s=0.1$')
    fig.tight_layout(); save(fig, 'figD_regimes')


# ------------------------------------------------------------------ E: convergence and residuals
def figE():
    lp = json.load(open(os.path.join(RS, 'bench_lp.json'))); nlp = json.load(open(os.path.join(RS, 'bench_nlp.json')))
    rr = json.load(open(os.path.join(RS, 'replay_rate.json')))
    fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.9))
    sep = lp['finite_separate']
    for key, col, lab, xk in [('space', C[0], 'LP: vary $N$ ($K=200$)', 'N'), ('time', C[1], 'LP: vary $K$ ($N=400$)', 'K')]:
        x = np.array([r[xk] for r in sep[key]]); g = np.abs([r['gap'] for r in sep[key]])
        ax[0].loglog(x, g, 'o-', color=col, ms=4, label=lab)
    for name, col in [('weak', C[2]), ('near_insulation', C[3]), ('PLA_5mm', C[4]), ('PLA_10mm', C[6])]:
        rows = lp[name]['rows']
        ax[0].loglog([r['K'] for r in rows], np.abs([r['gap'] for r in rows]), 's--', color=col, ms=3.5, lw=0.9,
                     label='LP, $N\\propto K$: ' + name.replace('_', ' '))
    xx = np.array([25, 400]); ax[0].loglog(xx, 0.5 / xx, color=INK2, lw=0.7, ls=':'); ax[0].text(200, 0.5 / 200 * 1.3, 'order 1', fontsize=6.5, color=INK2)
    from matplotlib.ticker import FixedLocator, NullLocator, FixedFormatter
    ax[0].xaxis.set_major_locator(FixedLocator([25, 50, 100, 200, 400])); ax[0].xaxis.set_major_formatter(FixedFormatter(['25', '50', '100', '200', '400'])); ax[0].xaxis.set_minor_locator(NullLocator())
    ax[0].set_xlabel('mesh parameter ($N$ or $K$)'); ax[0].set_ylabel(r'$|T_{N,K}/T^*-1|$')
    title(ax[0], '(a) transcription: convergence to $T^*$'); ax[0].legend(fontsize=5.6, loc='lower left')
    # (b) FV: hold drift and replay decreases
    Ns = [400, 800, 1600]; drift = [6.2e-7, 1.7e-7, 6.1e-8]
    ax[1].loglog(Ns, drift, 'o-', color=FAM['optimal'], ms=4, label='FV hold drift of optimum (baseline)')
    for key, col, lab in [('replay_same', C[1], 'candidate replayed as Robin, same grid'), ('replay_dt2', C[2], '... time levels doubled')]:
        v = [r[key]['decrease_all'] for r in rr if r['case'] != 'weak']
        Nv = [r['N'] for r in rr if r['case'] != 'weak']
        ax[1].scatter(np.array(Nv) * (1.0 if key == 'replay_same' else 1.08), np.maximum(v, 1e-12), s=10, color=col, label=lab, zorder=3)
    ax[1].axhline(DELTA_THETA, color='#a23b3b', lw=0.9, ls='--'); ax[1].text(420, DELTA_THETA * 1.4, r'tolerance $\delta_\theta$', fontsize=6.5, color='#a23b3b')
    ax[1].set_xlim(300, 2400); ax[1].set_ylim(1e-12, 1e-4)
    ax[1].xaxis.set_major_locator(FixedLocator([400, 800, 1600])); ax[1].xaxis.set_major_formatter(FixedFormatter(['400', '800', '1600'])); ax[1].xaxis.set_minor_locator(NullLocator())
    ax[1].set_xlabel('FV cells $N$'); ax[1].set_ylabel(r'decrease of $\theta_s$')
    title(ax[1], '(b) FV: non-monotone residue'); ax[1].legend(fontsize=5.6, loc='lower left')
    # (c) constraint residuals for every benchmark solution
    names, vals = [], []
    for name in ['weak', 'finite', 'near_insulation', 'PLA_5mm', 'PLA_10mm']:
        r = lp[name]['rows'][-1]
        names.append('LP ' + name.replace('near_insulation', 'near-ins.').replace('_', ' '))
        vals.append((r['res_eq'], r['res_ineq'], r['res_resim'], r['fvs_decrease_all']))
    for key, v in nlp.items():
        m = [x for x in v['meshes'] if x['n_ok'] > 0]
        if not m:
            continue
        m = m[-1]; best = min([x for x in m['runs'] if x['feasible_converged']], key=lambda x: x['T'])
        names.append('NLP ' + key.replace('near_insulation', 'near-ins.').replace('_lam', ' $\\lambda$=').replace('_R0.1', ' $R_h$=0.1').replace('_norate', ' no bound').replace('_', ' '))
        vals.append((np.nan, best['viol_mono'], best['viol_rate_over_R'], m.get('fvs_decrease_all', np.nan)))
    vals = np.array(vals, float); y = np.arange(len(names))
    for j, (lab, col, mk) in enumerate([('dynamics residual', C[0], 'o'), ('constraint violation (in-model)', C[1], 's'),
                                         ('LP: re-simulation / NLP: rate violation', C[2], '^'), ('decrease in independent CN replay', C[4], 'D')]):
        ax[2].scatter(np.maximum(vals[:, j], 1e-18), y, s=12, marker=mk, color=col, label=lab, zorder=3)
    ax[2].axvline(DELTA_THETA, color='#a23b3b', lw=0.9, ls='--')
    ax[2].set_xscale('log'); ax[2].set_xlim(1e-18, 1e-3); ax[2].set_yticks(y); ax[2].set_yticklabels(names, fontsize=5.6)
    ax[2].invert_yaxis(); ax[2].set_xlabel('residual / violation ($<10^{-18}$ shown at $10^{-18}$)', fontsize=7)
    title(ax[2], '(c) feasibility residuals'); ax[2].legend(fontsize=5.6, loc='upper center', bbox_to_anchor=(0.35, -0.2), ncol=2, frameon=False)
    fig.tight_layout(); save(fig, 'figE_convergence')


# ------------------------------------------------------------------ F: analytic vs numerical optimal control
def figF():
    lp = json.load(open(os.path.join(RS, 'bench_lp.json'))); nlp = json.load(open(os.path.join(RS, 'bench_nlp.json')))
    fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.9))
    c = lp['finite']['case']; Hh = Hold(c['B1'], c['ts']); Ts = lp['finite']['Tstar']
    tt = np.linspace(1e-6, 1.6 * Ts, 400)
    ax[0].plot(tt / Ts, [max(Hh.BD(t), c['B2']) for t in tt], color=INK, lw=2.6, alpha=0.35, label='Theorem 1: $\\max(B_D,B_2)$')
    r = lp['finite']['rows'][-1]; tau = np.array(r['tau']); B = np.array(r['B'])
    ax[0].plot(tau / Ts, B, color=C[1], lw=1.0, label='LP transcription, $N=K=200$')
    ax[0].plot(tau[:r['Kc'] + 1] / Ts, B[:r['Kc'] + 1], '.', color=C[1], ms=2)
    ax[0].set_xlim(0, 1.6); ax[0].set_xlabel(r'$\tau/T^*$'); ax[0].set_ylabel('$B(\\tau)$')
    title(ax[0], '(a) no rate bound ($B_1=2\\to1$, $t_s=0.1$)'); ax[0].legend(fontsize=6.3)
    v = nlp['finite_lam1']; TR = v['T_R']
    ax[1].plot(np.array(v['cand_tt']) / TR, v['cand_B'], color=INK, lw=2.6, alpha=0.35, label='ramp-then-hold candidate (FV)')
    for m, col in zip(v['meshes'], [C[2], C[0], C[1]]):
        if m['n_ok']:
            ax[1].plot(np.array(m['best_nodes']) / TR, m['best_B'], 'o-', ms=2.5, lw=0.9, color=col, label='NLP, $J=%d$, $N=%d$' % (m['J'], m['N']))
    ax[1].set_xlim(0, 1.3); ax[1].set_xlabel(r'$\tau/T_R$'); ax[1].set_ylabel('$B(\\tau)$')
    title(ax[1], '(b) rate bound, $\\lambda=1$'); ax[1].legend(fontsize=6.0)
    labels, g1, g2 = [], [], []
    for name in ['weak', 'finite', 'near_insulation', 'PLA_5mm', 'PLA_10mm']:
        labels.append('LP: ' + name.replace('near_insulation', 'near-ins.').replace('_', ' ')); g1.append(lp[name]['rows'][-1]['gap']); g2.append(lp[name]['gap_richardson'])
    for key, v in nlp.items():
        ms = [m for m in v['meshes'] if m['n_ok']]
        if not ms or 'norate' in key:
            continue
        labels.append('NLP: ' + key.replace('near_insulation', 'near-ins.').replace('_lam', ' $\\lambda$=').replace('_R0.1', ' $R_h$=0.1').replace('_', ' ')); g1.append(ms[-1]['gap_vs_candidate'])
        g2.append(2 * ms[-1]['gap_vs_candidate'] - ms[-2]['gap_vs_candidate'] if len(ms) > 1 else np.nan)
    y = np.arange(len(labels))
    ax[2].barh(y - 0.18, np.array(g1) * 100, 0.34, color=C[0], label='finest mesh')
    ax[2].barh(y + 0.18, np.array(g2) * 100, 0.34, color=C[3], label='Richardson-extrapolated')
    ax[2].axvline(0, color=INK, lw=0.8); ax[2].set_yticks(y); ax[2].set_yticklabels(labels, fontsize=5.8); ax[2].invert_yaxis()
    ax[2].set_xlabel('gap (%): LP vs $T^*$; NLP vs candidate $T_R$'); ax[2].grid(axis='y', visible=False)
    title(ax[2], '(c) optimality gaps'); ax[2].legend(fontsize=6.0, loc='upper right')
    fig.tight_layout(); save(fig, 'figF_benchmark')


# ------------------------------------------------------------------ G: uncertainty validation
def cp_upper(k, n, a=0.05):
    from scipy.stats import beta
    return 1.0 if k == n else float(beta.ppf(1 - a, k + 1, n - k))


def figG():
    V = json.load(open(os.path.join(RS, 'pla_validation.json')))
    scheds = [('near_optimal_nominal', 'candidate, nominal (not robust)'), ('near_optimal', 'candidate, frozen stretch'),
              ('sqrt', 'square root, frozen'), ('exponential', 'exponential, frozen'), ('cosine', 'cosine, frozen'), ('linear', 'linear, frozen')]
    cols = [INK2, FAM['optimal'], FAM['sqrt'], FAM['exponential'], FAM['cosine'], FAM['linear']]
    fig, ax = plt.subplots(1, 3, figsize=(7.8, 3.0), gridspec_kw=dict(width_ratios=[1.35, 1, 1]))
    for j, key in enumerate(['5mm', '10mm']):
        rows = V[key]['fresh']
        for i, (s, lab) in enumerate(scheds):
            rb = np.maximum([r[s]['rebound'] for r in rows], 1e-5)
            x = i + (j - 0.5) * 0.36 + np.random.default_rng(i).uniform(-0.12, 0.12, len(rb))
            ax[0].scatter(x, rb, s=2, color=cols[i], alpha=0.5 if j == 0 else 0.25, lw=0)
    ax[0].axhline(0.1, color='#a23b3b', lw=0.9, ls='--'); ax[0].text(5.6, 0.13, '0.1 K', fontsize=6.5, color='#a23b3b', ha='right')
    ax[0].set_yscale('log'); ax[0].set_ylim(1e-5, 5); ax[0].set_xticks(range(len(scheds)))
    ax[0].set_xticklabels(['cand.\nnominal', 'cand.\nrobust', 'sqrt', 'exp', 'cos', 'lin'], fontsize=6.3)
    ax[0].set_ylabel('rebound on fresh samples (K)')
    title(ax[0], '(a) fresh samples (left 5 mm, right 10 mm)')
    for j, key in enumerate(['5mm', '10mm']):
        rows = V[key]['fresh']; n = len(rows)
        for i, (s, lab) in enumerate(scheds):
            k = sum(r[s]['rebound'] > 0.1 for r in rows)
            dur = np.median([r[s]['duration'] for r in rows])
            ub = cp_upper(k, n)
            ax[1 + j].errorbar([dur], [k / n * 100], yerr=[[0], [(ub - k / n) * 100]], fmt='o', color=cols[i], ms=5, capsize=2, lw=1)
        ax[1 + j].set_xlabel('transition duration (s)'); ax[1 + j].set_ylabel('failure rate, rebound $>0.1$ K (%)')
        ax[1 + j].set_yscale('symlog', linthresh=1); ax[1 + j].set_ylim(-0.2, 100)
        title(ax[1 + j], '(%s) %s: failures (95%% upper bound)' % ('bc'[j], key.replace('mm', ' mm')))
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], marker='o', ls='', color=c_, label=l_) for c_, (_, l_) in zip(cols, scheds)]
    ax[2].legend(handles=hs, fontsize=5.6, loc='upper right')
    fig.tight_layout(); save(fig, 'figG_uncertainty')



# ------------------------------------------------------------------ consolidated: ramp families + depression
def figFam():
    fam = json.load(open(os.path.join(R2, 'families.json'))); dep = json.load(open(os.path.join(R2, 'depression.json')))
    cs = {n: c_shape(n)[0] / (np.pi ** 2 / 4) for n in SHAPES}
    fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.9), gridspec_kw=dict(width_ratios=[0.8, 1.6, 1.0]))
    weak = [c for c in fam if c['lam_w'] < 0.05]; names = ['sqrt', 'linear', 'exponential', 'cosine']; xb = np.arange(4)
    ax[0].bar(xb - 0.27, [cs[n] for n in names], 0.25, color=INK2)
    for j, c in enumerate(weak):
        ax[0].bar(xb + j * 0.27, [c[n]['ratio'] for n in names], 0.25, color=[FAM[n] for n in names], alpha=1 - 0.35 * j)
    ax[0].set_xticks(xb); ax[0].set_xticklabels(['sqrt', 'lin', 'exp', 'cos']); ax[0].set_ylabel(r'$T_g^{\min}/T^*$'); ax[0].set_ylim(0, 2.3)
    ax[0].text(-0.45, 2.25, 'grey: Abel $c_g/(\\pi^2/4)$\ncolour: FV', fontsize=6.0, va='top')
    title(ax[0], '(a) weak regime')
    fin = [c for c in fam if c['lam_w'] >= 0.05]; xs = np.arange(len(fin))
    for k, n in enumerate(['optimal'] + names):
        ax[1].semilogy(xs + (k - 2) * 0.1, [c[n]['ratio'] for c in fin], 'o', ms=4, color=FAM[n], mec='white', mew=0.5, label=LAB[n])
    ax[1].set_xticks(xs); ax[1].set_xticklabels(['%g/%g, %g' % (c['B1'], c['B2'], c['ts']) for c in fin], fontsize=5.6, rotation=50, ha='right')
    ax[1].set_ylim(0.8, 80)
    ax[1].set_xlabel(r'case: $B_1/B_2$, $t_s$'); ax[1].set_ylabel(r'$T_g^{\min}/T^*$ (FV)')
    title(ax[1], '(b) finite amplitude: no shape reaches $T^*$'); ax[1].legend(fontsize=6.0, ncol=3, loc='upper left')
    rs = np.array(dep['ratios'])
    for n in ['optimal', 'sqrt', 'exponential', 'linear', 'cosine']:
        ax[2].plot(rs, dep[n], 'o-', ms=2.5, color=FAM[n], lw=1.1)
    ax[2].axhline(dep['instant'], color=INK, ls='--', lw=0.9); ax[2].axvline(1, color=INK2, lw=0.7, ls=':')
    ax[2].set_xlabel(r'duration $T/T^*$'); ax[2].set_ylabel(r'max. depression of $\theta_s$')
    title(ax[2], '(c) depression vs duration')
    fig.tight_layout(); save(fig, 'figFam_families')


def figRate():
    import shutil
    for e in ('pdf', 'png'):
        shutil.copy(os.path.join(W, 'phase2_switching', 'figures', 'fig10_rate_constraint.' + e), os.path.join(FIG, 'figRate_rate.' + e))


# ------------------------------------------------------------------ consolidated: engineering demonstrations
def figDemo():
    nom = {(round(r['L'] * 1e3), r['R']): r for r in json.load(open(os.path.join(RS, 'pla_nominal.json')))}
    sw = json.load(open(os.path.join(R3, 'pla.json')))['sweep']; st = json.load(open(os.path.join(RS, 'steel.json')))
    fig, ax = plt.subplots(2, 3, figsize=(7.8, 5.2))
    a = ax[0, 0]; L = [s['L_mm'] for s in sw]
    a.plot(L, [s['rebound_inst'] for s in sw], 'o-', color=INK, ms=3, lw=1.1, label='abrupt-switch rebound (K)')
    a2 = a.twinx(); a2.plot(L, [s['Tstar_s'] for s in sw], 's-', color=FAM['optimal'], ms=3, lw=1.1); a2.set_ylabel('$T^*$ (s)', color=FAM['optimal'])
    a2.spines['right'].set_visible(True)
    for Lm in (5, 10):
        a.axvline(Lm, color=GRID, lw=3, zorder=0)
    a.set_xlabel('PLA thickness (mm)'); a.set_ylabel('rebound (K)'); a.set_ylim(0, 4.2)
    title(a, '(a) PLA: rebound and $T^*$ vs thickness')
    for j, mm in enumerate([5, 10]):
        r = nom[(mm, 2.0)]; hist = r['hist']; TR = r['near_optimal']['T_strict']
        a = ax[0, 1 + j]
        for nm, col, ls, lw in [('instant', INK, '--', 1.0), ('linear_at_TR', FAM['linear'], '-', 1.0), ('exponential_at_TR', FAM['exponential'], '-', 1.0),
                                ('sqrt_at_TR', FAM['sqrt'], '-', 1.0), ('near_optimal', FAM['optimal'], '-', 2.0)]:
            h = hist[nm]
            lab = {'instant': 'abrupt', 'linear_at_TR': 'linear', 'exponential_at_TR': 'exponential', 'sqrt_at_TR': 'square root', 'near_optimal': 'candidate'}[nm]
            a.plot(h['t'], h['T'], color=col, ls=ls, lw=lw, label='%s (%.2f K)' % (lab, h['rebound']) if h['rebound'] > 0.005 else lab + ' (none)')
        a.set_xlim(0, 2.2 * TR); a.set_xlabel('time after transition start (s)'); a.set_ylabel(r'surface temperature ($^\circ$C)')
        title(a, '(%s) PLA %d mm, all ramps lasting %.0f s' % ('bc'[j], mm, TR)); a.legend(fontsize=5.4, loc='lower left', ncol=2)
        a.set_ylim(a.get_ylim()[0] - 2.5, a.get_ylim()[1])
    a = ax[1, 0]
    labs = ['cand.', 'sqrt', 'exp', 'cos', 'lin']; keys = ['near_optimal', 'sqrt', 'exponential', 'cosine', 'linear']
    cols = [FAM['optimal'], FAM['sqrt'], FAM['exponential'], FAM['cosine'], FAM['linear']]
    x = np.arange(5); w = 0.2
    for k, (mm, R_, alpha) in enumerate([(5, 2.0, 1.0), (5, 0.1, 0.5), (10, 2.0, 1.0), (10, 0.1, 0.5)]):
        r = nom[(mm, R_)]
        v = [r[q]['T_strict'] for q in keys]
        a.bar(x + (k - 1.5) * w, v, w, color=cols, alpha=alpha, edgecolor='white', hatch='' if mm == 5 else '////')
    a.set_yscale('log'); a.set_xticks(x); a.set_xticklabels(labs); a.set_ylabel('strict minimum duration (s)')
    title(a, '(d) PLA: same actuator limit')
    a.text(0.02, 0.97, 'plain: 5 mm, hatched: 10 mm\nsolid: $R=2$, light: $R=0.1$', transform=a.transAxes, fontsize=5.8, va='top')
    for j, key in enumerate(['sched', 'temp']):
        a = ax[1, 1 + j]
        for nm, col, ls, lw, lab in [('instant', INK, '--', 1.0, 'abrupt'), ('linear_at_TR', FAM['linear'], '-', 1.0, 'linear, %.0f s' % st['near_optimal']['T']),
                                     ('near_optimal', FAM['optimal'], '-', 2.0, 'candidate, %.1f s' % st['near_optimal']['T']),
                                     ('linear_min', FAM['linear'], ':', 1.2, 'shortest linear, %.0f s' % st['linear']['T'])]:
            h = st['hist'][nm]
            a.plot(h['t'], h['h'] if key == 'sched' else h['T'], color=col, ls=ls, lw=lw, label=lab)
        if key == 'sched':
            a.set_yscale('log'); a.set_ylabel(r'$h$ (W m$^{-2}$K$^{-1}$)'); title(a, '(e) steel plate: schedules ($R=1000$)')
        else:
            a.set_ylabel(r'surface temperature ($^\circ$C)'); title(a, '(f) steel plate: surface temperature')
        a.set_xlim(0, 1.15 * st['linear']['T']); a.set_xlabel('time after transition start (s)'); a.legend(fontsize=5.6, loc='center right' if key == 'temp' else 'best')
    fig.tight_layout(); save(fig, 'figDemo_engineering')


if __name__ == '__main__':
    which = sys.argv[1:] or ['all']
    fns = dict(A=figA, B=figB, C=figC, D=figD, E=figE, F=figF, G=figG, Fam=figFam, Rate=figRate, Demo=figDemo)
    for k, f in fns.items():
        if 'all' in which or k in which:
            t0 = time.time(); f(); print(k, '%.0fs' % (time.time() - t0), flush=True)
