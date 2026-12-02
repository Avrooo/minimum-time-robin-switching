"""Figures 1-5 for the extension study (reads ../results, writes ../figures)."""
import os, json, warnings
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from switchrobin import Problem

warnings.filterwarnings('ignore')
HERE = os.path.dirname(__file__)
RES = os.path.join(HERE, '..', 'results'); FIG = os.path.join(HERE, '..', 'figures')
os.makedirs(FIG, exist_ok=True)

C = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
INK, INK2, GRID = '#191919', '#666666', '#e3e3e3'
LS = {0.02: '-', 0.1: '--', 0.5: ':'}
B1C = {0.5: C[0], 2.0: C[1], 10.0: C[2]}

plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
                     'lines.linewidth': 1.6, 'legend.frameon': False, 'axes.spines.top': False,
                     'axes.spines.right': False, 'savefig.dpi': 300, 'font.family': 'DejaVu Sans'})


def save(fig, name):
    fig.savefig(os.path.join(FIG, name + '.png'), bbox_inches='tight')
    fig.savefig(os.path.join(FIG, name + '.pdf'), bbox_inches='tight')
    plt.close(fig)


def load(n):
    return json.load(open(os.path.join(RES, n)))


def fig1():
    B1, ts = 2.0, 0.1
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
    pr0 = Problem(B1, B1, ts)
    t1 = np.linspace(1e-4, ts, 200)
    th1 = [1 - pr0.U1(t - ts) for t in t1]
    for k, B2 in enumerate([1.8, 1.0, 0.2]):
        pr = Problem(B1, B2, ts); t_ = pr.tau_star(); c_ = pr.tau_c(t_)
        tau = np.linspace(1e-5, 0.8, 600)
        th = [pr.theta_s(x) for x in tau]
        ax[0].plot(ts + tau, th, color=C[k], label=r'$B_2=%g$' % B2)
        ax[0].plot(ts + t_, pr.theta_s(t_), 'o', ms=5, color=C[k], mec='white', mew=1)
        if ts + c_ < 0.9:
            ax[0].plot(ts + c_, pr.theta_s(c_), 's', ms=5, color=C[k], mec='white', mew=1)
    ax[0].plot(t1, th1, color=INK, lw=1.6)
    ax[0].axhline(1 - pr0.U0, color=INK2, lw=0.8, ls=':')
    ax[0].axvline(ts, color=INK2, lw=0.8, ls=':')
    ax[0].set_xlabel('Fourier number $t$'); ax[0].set_ylabel(r'surface temperature $\theta_s$')
    ax[0].set_title(r'(a) $B_1=2,\ t_s=0.1$  (circle: $\tau^*$, square: $\tau_c$)', fontsize=8.5, loc='left')
    ax[0].legend(loc='lower right', fontsize=8); ax[0].set_xlim(0, 0.9); ax[0].set_ylim(0.2, 0.62)
    # (b) post-switch change on log time
    for k, B2 in enumerate([1.98, 1.8, 1.0, 0.2, 0.02]):
        pr = Problem(B1, B2, ts); t_ = pr.tau_star(); c_ = pr.tau_c(t_)
        tau = np.logspace(-7, np.log10(min(3 * c_, 80)), 500)
        d = np.array([pr.dtheta(x) for x in tau])
        ax[1].plot(tau, d / abs(pr.dtheta(t_)), color=C[k], label=r'$B_2=%g$' % B2)
        ax[1].plot([t_], [-1], 'o', ms=5, color=C[k], mec='white', mew=1)
        ax[1].plot([c_], [0], 's', ms=5, color=C[k], mec='white', mew=1)
    ax[1].set_xscale('log'); ax[1].axhline(0, color=INK2, lw=0.8)
    ax[1].set_ylim(-1.15, 1.6)
    ax[1].set_xlabel(r'time after switch $\tau$'); ax[1].set_ylabel(r'$[\theta_s(t_s+\tau)-\theta_s(t_s)]/|$dip$|$')
    ax[1].set_title('(b) normalised post-switch change', fontsize=8.5, loc='left')
    ax[1].legend(fontsize=7.5, loc='upper left', ncol=1)
    fig.tight_layout(); save(fig, 'fig1_post_switch')


def fig2():
    ext = load('ext_small.json')
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
    for e in ext:
        cv = e['curve']; D = np.array(cv['D']); t = np.array(cv['tstar'])
        ax[0].loglog(D, t, color=B1C[e['B1']], ls=LS[e['ts']])
        eta = np.array(cv['eps']) * max(1, e['B1'])
        el = np.abs(t / np.array(cv['lead']) - 1); ec = np.abs(t / np.array(cv['corr']) - 1)
        ax[1].loglog(eta, el, color=B1C[e['B1']], ls=LS[e['ts']])
        m = ec > 3e-13
        ax[1].loglog(eta[m], ec[m], color=B1C[e['B1']], ls=LS[e['ts']], alpha=0.55, lw=1.1)
    x = np.array([1e-5, 1e-2]); ax[0].loglog(x, 1e-1 * x ** 2, color=INK, lw=0.9)
    ax[0].set_xlabel(r'coefficient drop $\Delta B=B_1-B_2$'); ax[0].set_ylabel(r'minimum time $\tau^*$')
    ax[0].set_title(r'(a) $\tau^*$ versus $\Delta B$ (9 regimes)', fontsize=8.5, loc='left')
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=B1C[b], label=r'$B_1=%g$' % b) for b in B1C] + \
        [Line2D([], [], color=INK2, ls=LS[s], label=r'$t_s=%g$' % s) for s in LS] + \
        [Line2D([], [], color=INK, lw=0.9, label='slope 2')]
    ax[0].legend(handles=h, fontsize=7, loc='upper left')
    xe = np.array([1e-5, 1e-1])
    ax[1].loglog(xe, 1.5 * xe, color=INK, lw=0.8); ax[1].loglog(xe, 2 * xe ** 2, color=INK, lw=0.8, ls='-.')
    ax[1].text(1.5e-7, 3e-2, 'thick: leading law\n' + r'(black: $\propto\eta$)', fontsize=7.5)
    ax[1].text(2e-3, 1e-10, 'thin: corrected law\n' + r'(dash-dot: $\propto\eta^2$)', fontsize=7.5)
    ax[1].set_xlabel(r'$\eta=\varepsilon\max(1,B_1)$'); ax[1].set_ylabel('relative error')
    ax[1].set_title(r'(b) error of $\varepsilon^2/\pi$ and $\varepsilon^2/[\pi(1+B_2\varepsilon)^2]$', fontsize=8.5, loc='left')
    ax[1].set_ylim(1e-12, 1)
    fig.tight_layout(); save(fig, 'fig2_quadratic_scaling')


def fig3():
    ext = load('ext_small.json'); maps = load('maps.json')
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
    for e in ext:
        cv = e['curve']; eps = np.array(cv['eps']); r = np.array(cv['tc']) / np.array(cv['tstar'])
        dev = np.abs(r - 4); res = np.abs(r - np.array(cv['ratio2']))
        m = dev > 1e-12
        ax[1].loglog(eps[m], dev[m], color=B1C[e['B1']], ls=LS[e['ts']])
        m2 = res > 1e-11
        ax[1].loglog(eps[m2], res[m2], color=B1C[e['B1']], ls=LS[e['ts']], alpha=0.5, lw=1.0)
    xe = np.array([1e-5, 3e-2])
    ax[1].loglog(xe, 30 * xe ** 2, color=INK, lw=0.8); ax[1].text(1.2e-6, 3e-4, 'thick: $|\\tau_c/\\tau^*-4|$\n(black: $\\propto\\varepsilon^2$)', fontsize=7)
    ax[1].loglog(xe, 300 * xe ** 3, color=INK, lw=0.8, ls='-.'); ax[1].text(1.2e-6, 1e-1, r'thin: $|\tau_c/\tau^*-(4-\kappa\varepsilon^2)|$ (dash-dot: $\propto\varepsilon^3$)', fontsize=7)
    ax[1].set_xlabel(r'$\varepsilon=\Delta B\,u_0(1)/p(1)$'); ax[1].set_ylabel(r'$|\tau_c/\tau^*-4|$')
    ax[1].set_title(r'(b) convergence to 4 and residual', fontsize=8.5, loc='left'); ax[1].set_ylim(1e-11, 10)
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=B1C[b], label=r'$B_1=%g$' % b) for b in B1C] + \
        [Line2D([], [], color=INK2, ls=LS[q], label=r'$t_s=%g$' % q) for q in LS]
    ax[1].legend(handles=h, fontsize=6.5, loc='lower right')
    # (a) ratio over the full drop range for B1 = 2 and three ts, plus flux-regime curve
    fr = np.linspace(0.005, 0.99, 90)
    for k, ts in enumerate([0.001, 0.01, 0.1, 1.0]):
        R = []
        for r in fr:
            pr = Problem(2.0, 2.0 * (1 - r), ts); t_ = pr.tau_star(); R.append(pr.tau_c(t_) / t_)
        ax[0].semilogy(fr, R, color=C[k], label=r'$B_1=2,\ t_s=%g$' % ts)
    rr = np.linspace(0, 0.99, 200); ax[0].semilogy(rr, 4 / (1 - rr ** 2), color=INK, lw=0.9, ls='--',
                                                    label=r'$4/(1-r^2)$ (flux regime)')
    ax[0].axhline(4, color=INK2, lw=0.8, ls=':')
    ax[0].set_xlabel(r'relative drop $r=\Delta B/B_1$'); ax[0].set_ylabel(r'$\tau_c/\tau^*$')
    ax[0].set_title('(a) ratio across the full drop range', fontsize=8.5, loc='left'); ax[0].legend(fontsize=7)
    fig.tight_layout(); save(fig, 'fig3_ratio_four')


def fig4():
    neu = load('neumann.json')['rows']
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.8))
    for B1 in B1C:
        for ts in LS:
            R = [d for d in neu if d['B1'] == B1 and d['ts'] == ts]
            b2 = np.array([d['B2'] for d in R])
            ax[0].semilogx(b2, [d['tstar'] for d in R], 'o', ms=3.5, color=B1C[B1], mec='none')
            ax[0].semilogx(b2, [d['tstar_log'] for d in R], color=B1C[B1], ls=LS[ts], lw=1.0)
            ax[1].semilogx(b2, [d['tc'] * d['B2'] / d['L'] for d in R], 'o', ms=3.5, color=B1C[B1], mec='none')
            ax[1].semilogx(b2, [d['tc_two'] * d['B2'] / d['L'] for d in R], color=B1C[B1], ls=LS[ts], lw=1.0)
            ax[2].loglog(b2, [d['ratio'] for d in R], 'o', ms=3.5, color=B1C[B1], mec='none')
            ax[2].loglog(b2, [d['tc_two'] / d['tstar_log'] for d in R], color=B1C[B1], ls=LS[ts], lw=1.0)
    ax[0].set_xlabel('$B_2$'); ax[0].set_ylabel(r'$\tau^*$'); ax[0].set_title('(a) logarithmic law', fontsize=8.5, loc='left')
    ax[1].set_xlabel('$B_2$'); ax[1].set_ylabel(r'$B_2\tau_c/L$'); ax[1].set_title('(b) inverse-Biot law', fontsize=8.5, loc='left')
    ax[1].axhline(1, color=INK2, lw=0.8, ls=':')
    ax[2].set_xlabel('$B_2$'); ax[2].set_ylabel(r'$\tau_c/\tau^*$'); ax[2].set_title('(c) ratio divergence', fontsize=8.5, loc='left')
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=B1C[b], label=r'$B_1=%g$' % b) for b in B1C] + \
        [Line2D([], [], color=INK2, marker='o', ls='none', ms=3.5, label='computed'),
         Line2D([], [], color=INK2, label='asymptotic law')]
    ax[2].legend(handles=h, fontsize=6.8, loc='upper right')
    fig.tight_layout(); save(fig, 'fig4_log_vs_inverse_biot')


def fig5():
    maps = load('maps.json')
    fig, ax = plt.subplots(3, 3, figsize=(7.4, 8.4), sharey=True)
    fig.subplots_adjust(hspace=0.55, wspace=0.22)
    norm = LogNorm(1e-6, 1)
    rows = [('E_lead', 'frac', r'$\Delta B/B_1$', r'$\tau^*$ vs $\varepsilon^2/\pi$'),
            ('E_log', 'b2frac', r'$B_2/B_1$', r'$\tau^*$ vs log law'),
            ('E_invB2', 'b2frac', r'$B_2/B_1$', r'$\tau_c$ vs $L/B_2+C_c$')]
    for j, B1 in enumerate(['0.5', '2.0', '10.0']):
        m = maps[B1]; ts = np.array(m['ts'])
        for i, (key, xk, xl, tl) in enumerate(rows):
            x = np.array(m[xk]); E = np.abs(np.array(m[key])) + 1e-16
            pc = ax[i, j].pcolormesh(x, ts, E, norm=norm, cmap='Blues', shading='auto')
            cs = ax[i, j].contour(x, ts, E, levels=[0.01, 0.05], colors=[INK, C[1]], linewidths=[0.9, 1.2])
            ax[i, j].set_xscale('log'); ax[i, j].set_yscale('log'); ax[i, j].grid(False)
            ax[i, j].set_xlabel(xl, fontsize=8)
            if j == 0:
                ax[i, j].set_ylabel(r'$t_s$')
            ax[i, j].set_title(r'%s, $B_1=%s$' % (tl, B1.rstrip('0').rstrip('.')), fontsize=7.5, loc='left')
    cb = fig.colorbar(pc, ax=ax, shrink=0.6, pad=0.02); cb.set_label('|relative error|  (contours: 1% black, 5% orange)')
    save(fig, 'fig5_error_maps')


if __name__ == '__main__':
    fig1(); fig2(); fig3(); fig4(); fig5()
    print('figures written')
