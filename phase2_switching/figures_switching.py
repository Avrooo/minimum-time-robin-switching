"""Figures 6-11 for the optimal-switching phase."""
import os, sys, json, warnings
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
warnings.filterwarnings('ignore')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from optimal import Hold, f_rate, c_shape, SHAPES

R = 'results'; FIG = 'figures'; os.makedirs(FIG, exist_ok=True)
C = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
INK, INK2, GRID = '#191919', '#666666', '#e3e3e3'
FAM = {'optimal': C[0], 'sqrt': C[1], 'linear': C[2], 'exponential': C[3], 'cosine': C[4], 'instant': INK}
LAB = {'optimal': 'exact optimum', 'sqrt': 'square root', 'linear': 'linear', 'exponential': 'exponential (k=3)',
       'cosine': 'cosine', 'instant': 'instantaneous'}
B1C = {0.5: C[0], 2.0: C[1], 10.0: C[2]}
LS = {0.02: '-', 0.1: '--', 0.5: ':'}
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
                     'lines.linewidth': 1.6, 'legend.frameon': False, 'axes.spines.top': False,
                     'axes.spines.right': False, 'savefig.dpi': 300})


def save(fig, n):
    fig.savefig(os.path.join(FIG, n + '.png'), bbox_inches='tight'); fig.savefig(os.path.join(FIG, n + '.pdf'), bbox_inches='tight')
    plt.close(fig)


def fig6():
    dep = json.load(open(os.path.join(R, 'depression.json')))
    T = dep['T']; H = Hold(2.0, 0.1)
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
    x = np.linspace(0, 1.3, 400)
    ax[0].plot(x, [max(H.BD(t * T), 1.0) if t > 0 else 2.0 for t in x], color=FAM['optimal'], label=LAB['optimal'])
    for fam in ['sqrt', 'linear', 'exponential', 'cosine']:
        g = SHAPES[fam][0]
        ax[0].plot(x, [2 - g(min(t, 1.0)) for t in x], color=FAM[fam], label=LAB[fam], lw=1.2)
    ax[0].set_xlabel(r'$\tau/T^*$'); ax[0].set_ylabel(r'Biot number $B(t_s+\tau)$')
    ax[0].set_title(r'(a) schedules of duration $T^*$ ($B_1=2\to B_2=1$, $t_s=0.1$)', fontsize=8.3, loc='left')
    ax[0].legend(fontsize=7)
    for fam in ['instant', 'linear', 'cosine', 'exponential', 'sqrt', 'optimal']:
        h = dep['hist'][fam]; t = np.array(h['tau']); th = np.array(h['theta'])
        ax[1].plot(t / T, th - th[0], color=FAM[fam], ls='--' if fam == 'instant' else '-', lw=1.2 if fam != 'optimal' else 2.0,
                   label=LAB[fam])
    ax[1].axhline(0, color=INK2, lw=0.8)
    ax[1].set_xlabel(r'$\tau/T^*$'); ax[1].set_ylabel(r'$\theta_s(t_s+\tau)-\theta_s(t_s)$')
    ax[1].set_title('(b) surface temperature (FV); only the optimum never falls', fontsize=8.3, loc='left')
    ax[1].set_ylim(-0.055, 0.06); ax[1].set_xlim(0, 3)
    fig.tight_layout(); save(fig, 'fig6_optimal_schedule')


def fig7():
    d = json.load(open(os.path.join(R, 'exact.json')))
    from switchrobin import Problem
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
    sweep = []
    for B1 in B1C:
        for ts in LS:
            H = Hold(B1, ts)
            q = np.concatenate([np.logspace(-6, -1, 26), np.linspace(0.12, 0.88, 14), 1 - np.logspace(-1, -4, 12)])
            rat = []
            for qq in q:
                pr = Problem(B1, B1 * qq, ts)
                rat.append(H.Tstar(B1 * qq) / pr.tau_star())
            sweep.append(dict(B1=B1, ts=ts, q=q.tolist(), ratio=rat))
            ax[0].semilogx(q, rat, color=B1C[B1], ls=LS[ts])
            rr = [r for r in d['rows'] if r['B1'] == B1 and r['ts'] == ts and 'tau_inst' in r]
            lam = np.array([r['lam_w'] for r in rr]); w = np.array([r['T'] / r['T_weak'] for r in rr])
            m = lam <= 1
            ax[1].loglog(lam[m], np.abs(w[m] - 1), color=B1C[B1], ls=LS[ts])
    json.dump(sweep, open(os.path.join(R, 'speed_limit_sweep.json'), 'w'))
    ax[0].axhline(np.pi ** 2 / 4, color=INK, lw=0.9); ax[0].axhline(4, color=INK, lw=0.9, ls='-.')
    ax[0].text(1.5e-6, np.pi ** 2 / 4 + 0.12, r'$\pi^2/4$ (weak limit)', fontsize=7.5)
    ax[0].text(1.5e-6, 4.12, r'$4$ (Neumann limit)', fontsize=7.5)
    ax[0].set_xlabel(r'$B_2/B_1$'); ax[0].set_ylabel(r'$T^*/\tau^*_{\rm inst}$')
    ax[0].set_title('(a) normalised minimum switching time', fontsize=8.5, loc='left')
    h = [Line2D([], [], color=B1C[b], label=r'$B_1=%g$' % b) for b in B1C] + \
        [Line2D([], [], color=INK2, ls=LS[s], label=r'$t_s=%g$' % s) for s in LS]
    ax[0].legend(handles=h, fontsize=6.5, loc='upper left', ncol=2)
    ax[0].set_ylim(2.2, None)
    x = np.array([1e-5, 1e-1]); ax[1].loglog(x, 0.3 * x, color=INK, lw=0.8)
    ax[1].set_xlabel(r'$\lambda_w=\varepsilon(B_1+t_s^{-1/2})$'); ax[1].set_ylabel(r'$|T^*/(\pi\varepsilon^2/4)-1|$')
    ax[1].set_title(r'(b) approach to the weak law (black: slope 1)', fontsize=8.5, loc='left')
    fig.tight_layout(); save(fig, 'fig7_speed_limit')


def fig8():
    fam = json.load(open(os.path.join(R, 'families.json')))
    cs = {n: c_shape(n)[0] / (np.pi ** 2 / 4) for n in SHAPES}
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw=dict(width_ratios=[1, 2.2]))
    weak = [c for c in fam if c['lam_w'] < 0.05]
    names = ['sqrt', 'linear', 'exponential', 'cosine']
    xb = np.arange(len(names))
    ax[0].bar(xb - 0.27, [cs[n] for n in names], 0.25, color=INK2)
    for j, c in enumerate(weak):
        ax[0].bar(xb + (j * 0.27), [c[n]['ratio'] for n in names], 0.25, color=[FAM[n] for n in names], alpha=1 - 0.35 * j)
    ax[0].text(-0.45, 2.0, 'grey: Abel constant $c_g/(\\pi^2/4)$\nsolid: FV, $B_1=0.5$; light: FV, $B_1=2$', fontsize=6.3, va='top')
    ax[0].set_xticks(xb); ax[0].set_xticklabels(['sqrt', 'lin', 'exp', 'cos'])
    ax[0].set_ylabel(r'$T_g^{\min}/T^*$'); ax[0].set_ylim(0, 2.3)
    ax[0].set_title(r'(a) weak regime ($\lambda_w=0.02$)', fontsize=8.5, loc='left')
    fin = [c for c in fam if c['lam_w'] >= 0.05]
    xs = np.arange(len(fin))
    for k, n in enumerate(['optimal'] + names):
        ax[1].semilogy(xs + (k - 2) * 0.1, [c[n]['ratio'] for c in fin], 'o', ms=4.5, color=FAM[n], mec='white', mew=0.6, label=LAB[n])
    ax[1].set_xticks(xs)
    ax[1].set_xticklabels(['%g/%g\n%g' % (c['B1'], c['B2'], c['ts']) for c in fin], fontsize=6)
    ax[1].set_xlabel(r'case: $B_1/B_2$, $t_s$'); ax[1].set_ylabel(r'$T_g^{\min}/T^*$ (FV)')
    ax[1].set_title('(b) finite amplitude: no shape beats the optimum', fontsize=8.5, loc='left')
    ax[1].legend(fontsize=6.5, ncol=3, loc='upper left')
    fig.tight_layout(); save(fig, 'fig8_family_minimum_durations')


def fig9():
    dep = json.load(open(os.path.join(R, 'depression.json')))
    fig, ax = plt.subplots(figsize=(4.4, 3.0))
    rs = np.array(dep['ratios'])
    for fam in ['optimal', 'sqrt', 'exponential', 'linear', 'cosine']:
        ax.plot(rs, dep[fam], 'o-', ms=3, color=FAM[fam], label=LAB[fam], lw=1.3)
    ax.axhline(dep['instant'], color=INK, ls='--', lw=1.0, label=LAB['instant'])
    ax.axvline(1, color=INK2, lw=0.8, ls=':')
    ax.set_xlabel(r'ramp duration $T/T^*$'); ax.set_ylabel(r'maximum depression of $\theta_s$')
    ax.set_title(r'Depression vs duration ($B_1=2\to1$, $t_s=0.1$, FV)', fontsize=8.5, loc='left')
    ax.legend(fontsize=7)
    fig.tight_layout(); save(fig, 'fig9_depression')


def fig10():
    rate = json.load(open(os.path.join(R, 'rate.json'))); rw = json.load(open(os.path.join(R, 'rate_weak.json')))
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
    lam = np.logspace(-1, 1.5, 200)
    ax[0].loglog(lam, [f_rate(l) for l in lam], color=INK, lw=1.2, label='weak-limit law $f(\\lambda)$')
    ax[0].loglog(lam, 1 / lam, color=INK2, lw=0.8, ls=':', label='linear at max. rate')
    for tag, col in [('baseline', C[1]), ('B1=0.5', C[0]), ('B1=10', C[2])]:
        r = [x for x in rate if x['case'] == tag]
        ax[0].loglog([x['lam'] for x in r], [x['ratio'] for x in r], 'o', ms=4.5, color=col, mec='white', mew=0.6,
                     label='FV, finite amplitude, ' + tag.replace('baseline', '$B_1=2$').replace('B1=', '$B_1=') + ('$' if tag != 'baseline' else ''))
    ax[0].loglog([x['lam'] for x in rw], [x['ratio'] for x in rw], 's', ms=5, color=C[6], mfc='none', label='FV, weak regime')
    ax[0].axvline(np.pi ** 2 / 16, color=INK2, lw=0.7, ls='--')
    ax[0].set_xlabel(r'$\lambda=R\,T^*/\Delta B$'); ax[0].set_ylabel(r'$T_R/T^*$'); ax[0].set_ylim(0.9, 6)
    ax[0].set_title('(a) rate-limited minimum duration', fontsize=8.5, loc='left'); ax[0].legend(fontsize=6.2)
    # schedules from the weak law
    from optimal import phi_rate
    for k, l in enumerate([0.62, 1.0, 2.0, 5.0]):
        a = (np.pi / 4) ** 2 / l ** 2; rho = l
        t = np.linspace(0, 2.0, 400)
        ax[1].plot(t, 1 - phi_rate(t, rho, a), color=C[k], label=r'$\lambda=%g$' % l)
    ax[1].plot(np.linspace(0, 2, 400), 1 - np.minimum(np.sqrt(np.linspace(0, 2, 400)), 1), color=INK, lw=1.0, ls='--', label='unconstrained (sqrt)')
    ax[1].set_xlabel(r'$\tau/T^*$'); ax[1].set_ylabel(r'$(B-B_2)/\Delta B$')
    ax[1].set_title('(b) weak-limit optimal schedules: ramp, then hold', fontsize=8.5, loc='left'); ax[1].legend(fontsize=6.8)
    fig.tight_layout(); save(fig, 'fig10_rate_constraint')


def fig11():
    demo = json.load(open(os.path.join(R, 'demo.json')))
    fig, ax = plt.subplots(2, 2, figsize=(7.4, 5.6))
    for j, (name, r) in enumerate(demo.items()):
        t = np.array(r['curve_tau_s'])
        ax[0, j].plot(t, r['curve_h_opt'], color=FAM['optimal'], lw=2, label='exact optimum (%.0f s)' % r['optimal_min_s'])
        ax[0, j].plot(t, r['curve_h_rate'], color=C[6], lw=1.2, ls='--', label='rate-limited optimum (%.0f s)' % r['rate_opt_s'])
        ax[0, j].plot(t, r['curve_h_lin'], color=FAM['linear'], lw=1.2, label='shortest linear (%.0f s)' % r['linear_min_s'])
        ax[0, j].set_xlabel('time after switch start (s)'); ax[0, j].set_ylabel(r'$h$ (W m$^{-2}$ K$^{-1}$)')
        ax[0, j].set_yscale('log'); ax[0, j].legend(fontsize=6.6)
        ax[0, j].set_title(('(a) ' if j == 0 else '(b) ') + name.split(',')[0] + ': schedules', fontsize=8.3, loc='left')
        for key, col, ls, lab in [('instant', INK, '--', 'instantaneous'), ('linear', FAM['linear'], '-', 'linear, duration $T^*$'),
                                  ('optimal', FAM['optimal'], '-', 'exact optimum'), ('linear_min', FAM['linear'], ':', 'shortest linear')]:
            h = r['hist'][key]
            ax[1, j].plot(h['t_s'], h['T'], color=col, ls=ls, lw=2 if key == 'optimal' else 1.2, label=lab)
        ax[1, j].set_xlabel('time after switch start (s)'); ax[1, j].set_ylabel(r'surface temperature ($^\circ$C)')
        ax[1, j].set_title(('(c) ' if j == 0 else '(d) ') + 'surface temperature (model)', fontsize=8.3, loc='left')
        ax[1, j].legend(fontsize=6.6)
        ax[1, j].set_xlim(0, min(1.2 * r['linear_min_s'], max(r['hist']['optimal']['t_s'])))
    fig.tight_layout(); save(fig, 'fig11_engineering_demo')


if __name__ == '__main__':
    fig6(); fig7(); fig8(); fig9(); fig10(); fig11(); print('ok')
