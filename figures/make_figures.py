"""make_figures.py -- regenerate every manuscript figure from the saved data (pkg/data).

Run from pkg/figures:  python derived.py   (once; ~2 min)  then  python make_figures.py [fig1 fig2 ...]
Outputs: pkg/figures/out/fig*.pdf (vector) and .png (300 dpi) at final PRD widths."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path += [HERE, os.path.join(HERE, '..', 'code', 'beam')]
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors, ticker
from scipy.integrate import simpson
import figstyle as fs

DATA = os.path.join(HERE, '..', 'data'); DER = os.path.join(DATA, 'derived')
OUT = os.path.join(HERE, 'out'); os.makedirs(OUT, exist_ok=True)
C = fs.COL
R_QED = 4/7
rd = lambda f: pd.read_csv(os.path.join(DATA, f))


def amp_iioo(theta, r):
    """A_iioo/(8 c2 s^2) = -r + (t^2+u^2)/s^2 with t,u = -s(1 -/+ cos theta)/2 (plain 2->2, CM frame)."""
    c = np.cos(theta)
    return -r + (1 + c**2)/2


# ----------------------------------------------------------------------------- Fig. 1
def _dbl(ax, p, d, col, L=0.19, lw=0.9):
    """double-headed polarization arrow of half-length L centred at p along unit vector d"""
    ax.annotate('', xy=p + L*d, xytext=p - L*d, arrowprops=dict(arrowstyle='<->,head_length=0.25,head_width=0.12', color=col, lw=lw, shrinkA=0, shrinkB=0))


def fig1():
    from matplotlib.patches import Arc, Rectangle
    fig = plt.figure(figsize=(fs.W2, 6.2*fs.CM))
    axS = fig.add_axes([0.005, 0.10, 0.165, 0.80])      # side view
    axE = fig.add_axes([0.175, 0.06, 0.235, 0.86])      # end-on view along x
    axB = fig.add_axes([0.495, 0.19, 0.25, 0.62])
    axC = fig.add_axes([0.835, 0.19, 0.155, 0.62])
    phi, chi = np.radians(71.5), np.radians(67.79235)
    ink = C['ink']
    # --- side view: projection on the (x, rho) half-plane; beams arrive on the backward cone, signal leaves on the forward cone
    ax = axS; ax.set_aspect('equal'); ax.set_axis_off()
    ax.plot([-1.15, 1.2], [0, 0], color=C['grey'], lw=0.6, ls=(0, (3, 2)))
    ax.text(1.22, 0.0, r'$\hat x$', color=C['grey'], fontsize=8, va='center')
    gen = np.array([np.cos(phi), np.sin(phi)])
    for sy in (1, -1):
        ax.plot([-1.0*gen[0], 1.0*gen[0]], [-sy*gen[1], sy*gen[1]], color=C['light'], lw=0.7)
    def arr(p0, p1, col, lw=1.8):
        ax.annotate('', xy=p1, xytext=p0, arrowprops=dict(arrowstyle='-|>', color=col, lw=lw, mutation_scale=9, shrinkA=0, shrinkB=0))
    arr(-1.0*gen*np.array([1, 1]), -0.08*gen, ink)                 # beam 1 (from -n1)
    arr(-1.0*gen*np.array([1, -1]), -0.08*gen*np.array([1, -1]), ink)
    ax.text(-0.42, -0.98, r'$k_1$', fontsize=8, ha='center'); ax.text(-0.42, 0.93, r'$k_2$', fontsize=8, ha='center')
    arr(0.08*gen, 1.0*gen, C['c1'], lw=2.0)
    ax.text(0.40, 1.02, r'$k_4$', color=C['c1'], fontsize=8, ha='center')
    ax.add_patch(Arc((0, 0), 0.75, 0.75, theta1=0, theta2=np.degrees(phi), color=ink, lw=0.6))
    ax.text(0.40, 0.17, r'$\varphi$', fontsize=8)
    ax.text(0.0, -1.32, 'side view', fontsize=8, ha='center', color=C['grey'])
    ax.set_xlim(-1.15, 1.35); ax.set_ylim(-1.4, 1.25)
    # --- end-on view (looking along +x): azimuths on the cone; CM angle = chi_3
    ax = axE; ax.set_aspect('equal'); ax.set_axis_off()
    t = np.linspace(0, 2*np.pi, 300); ax.plot(np.cos(t), np.sin(t), color=C['light'], lw=0.8)
    ax.plot(0, 0, '+', color=C['grey'], ms=5, mew=0.7)
    pos = {1: 0.0, 2: np.pi, 3: chi, 4: chi + np.pi}
    lab = {1: r'$k_1$ (i)', 2: r'$k_2$ (i)', 3: r'$k_3$ (o)', 4: r'$k_4$ signal (o)'}
    for j, a in pos.items():
        p = np.array([np.cos(a), np.sin(a)]); rad = p; tan = np.array([-np.sin(a), np.cos(a)])
        col = C['c1'] if j == 4 else ink
        ax.plot(*p, 'o', ms=4.5, color=col, zorder=4)
        _dbl(ax, p, tan if j in (1, 2) else rad, col)
        off = {1: (0.10, -0.20), 2: (-0.10, 0.2), 3: (0.10, 0.18), 4: (0.0, -0.30)}[j]
        ha = {1: 'left', 2: 'right', 3: 'left', 4: 'center'}[j]
        ax.text(p[0] + off[0], p[1] + off[1], lab[j], fontsize=8, ha=ha, va='center', color=col)
    ax.add_patch(Arc((0, 0), 0.62, 0.62, theta1=0, theta2=np.degrees(chi), color=ink, lw=0.6))
    ax.text(0.40*np.cos(chi/2)+0.02, 0.40*np.sin(chi/2), r'$\chi_3=\theta_{\rm CM}$', fontsize=8, ha='left', va='bottom')
    p4 = np.array([np.cos(pos[4]), np.sin(pos[4])])
    ax.text(0.0, 1.42, 'view along the cone axis', fontsize=8, ha='center', color=C['grey'])
    ax.text(0.0, -1.62, r'o-analyzer + detector on $k_4$', fontsize=8, ha='center', color=C['c1'])
    ax.set_xlim(-1.55, 1.55); ax.set_ylim(-1.75, 1.55)

    # (b) signed ii->oo amplitude in the CM frame
    th = np.linspace(0, np.pi, 721); deg = np.degrees(th)
    curves = [(R_QED, r'QED', C['c1'], '-'),
              (R_QED*1.1, r'$1.1\,r_{\rm QED}$', '#7FB8DA', (0, (4, 2))),
              (1.0, r'BI ($r=1$)', C['bi'], '-'),
              (R_QED/1.1, r'$r_{\rm QED}/1.1$', '#7FB8DA', (0, (1, 1.5)))]
    axB.axhline(0, color=C['grey'], lw=0.6)
    for r, lb, col, ls in curves:
        axB.plot(deg, amp_iioo(th, r), color=col, ls=ls, lw=1.6 if r == R_QED else 1.1, label=lb)
    t0 = np.degrees(np.arccos(np.sqrt(2*R_QED-1)))
    axB.plot([t0, 180-t0], [0, 0], 'o', ms=4, mfc='white', mec=C['c1'], mew=1.2, zorder=5)
    axB.annotate(f'{t0:.2f}°', (t0, 0), xytext=(75, 0.27), ha='center', fontsize=8, color=C['c1'],
                 arrowprops=dict(arrowstyle='-', lw=0.6, color=C['c1']))
    axB.set_xlim(0, 180); axB.set_xticks([0, 45, 90, 135, 180])
    axB.set_xlabel(r'CM scattering angle $\theta_{\rm CM}$ (deg)')
    axB.set_ylabel(r'$\mathcal{A}_{ii\to oo}\,/\,(8c_2s^2)$')
    axB.set_ylim(-0.56, 0.5)
    axB.legend(loc='lower left', ncol=2, fontsize=8, handlelength=1.8, columnspacing=1.0, bbox_to_anchor=(-0.02, 1.0), borderaxespad=0.1)

    # (c) zero azimuth on the OPAL cone vs r (plane wave)
    z = pd.read_csv(os.path.join(DER, 'pw_zero_vs_r.csv'))
    for v, col, lb, dy in (('1c', C['c1'], 'one-colour', 4.0), ('3c', C['c3'], 'three-colour', 9.5)):
        zz = z[z.variant == v]
        axC.plot(zz.r_over_rQED, zz.chi0_deg, color=col, lw=1.5)
        if v == '3c':
            last = zz.dropna().iloc[-1]
            axC.plot(last.r_over_rQED, last.chi0_deg, 'x', color=col, ms=4, mew=1.2)
            axC.text(last.r_over_rQED+0.006, last.chi0_deg+2.0, 'zero\nends', fontsize=8, color=col, ha='left', va='bottom')
        axC.text(0.903, zz.chi0_deg.iloc[0] + dy, lb, color=col, fontsize=8, ha='left', va='bottom')
    axC.axvline(1.0, color=C['grey'], lw=0.6, ls=(0, (2, 2)))
    axC.set_xlim(0.9, 1.1); axC.set_ylim(0, 90); axC.set_yticks([0, 30, 60, 90])
    axC.set_xlabel(r'$r/r_{\rm QED}$'); axC.set_ylabel(r'zero azimuth $\chi_0$ (deg)')
    fig.text(0.008, 0.93, 'a', fontsize=10, fontweight='bold')
    fs.letter(axB, 'b', dx=-0.06, dy=0.12); fs.letter(axC, 'c', dx=-0.055, dy=0.12)
    fs.save(fig, 'fig1_geometry_zero', OUT); plt.close(fig)


# ----------------------------------------------------------------------------- Fig. 2
def fig2():
    d = np.load(os.path.join(DATA, 'opal_maps_yields.npz')); AG = d['AG']; ang = np.degrees(np.arctan(AG))
    zj = {e['case']: e for e in json.load(open(os.path.join(DATA, 'opal_zero.json')))}
    cuts = rd('opal_cone_cuts.csv')
    fig = plt.figure(figsize=(fs.W2, 5.6*fs.CM))
    axs = [fig.add_axes([0.065, 0.19, 0.215, 0.70]), fig.add_axes([0.335, 0.19, 0.215, 0.70])]
    cax = fig.add_axes([0.560, 0.19, 0.009, 0.70])
    axc = fig.add_axes([0.735, 0.19, 0.255, 0.70])
    norm = mcolors.LogNorm(1e-3, 1)
    for ax, case, lab, col in ((axs[0], 'opal1c', r'one-colour ($\omega,\omega,\omega\to\omega$)', C['c1']), (axs[1], 'opal3c', r'three-colour ($2\omega,2\omega,\omega\to3\omega$)', C['c3'])):
        M = d[case]; W = d['ws_'+case]; rho = simpson(M, x=W, axis=0)[..., 0]
        im = ax.pcolormesh(ang, ang, (rho/rho.max()).T, norm=norm, cmap='magma', shading='gouraud', rasterized=True)
        ax.set_xlim(-30, 30); ax.set_ylim(-30, 30); ax.set_aspect('equal')
        ax.set_xticks([-30, -15, 0, 15, 30]); ax.set_yticks([-30, -15, 0, 15, 30])
        ax.set_xlabel(r'$u$ (deg)'); ax.set_title(lab, fontsize=8.5, color=col)
    axs[0].set_ylabel(r'$v$ (deg)'); axs[1].set_yticklabels([])
    cb = fig.colorbar(im, cax=cax); cb.set_label(r'$dN_o/d\Omega$ / peak', fontsize=8)
    cb.ax.tick_params(labelsize=8)
    for case, col, lab in (('opal1c', C['c1'], 'one-colour'), ('opal3c', C['c3'], 'three-colour')):
        cc = cuts[cuts.case == case]
        axc.plot(cc.v_deg, cc.rho_o/cc.rho_o.max(), color=col, lw=1.5, label=f'{lab}, $\\omega_4$-integrated')
        axc.plot(cc.v_deg, cc.rho_o_w0/cc.rho_o_w0.max(), color=col, lw=0.9, ls=(0, (2, 1.5)), label=f'{lab}, at $\\omega_4=\\omega_{{4,0}}$')
    axc.set_yscale('log'); axc.set_ylim(3e-6, 2); axc.set_xlim(-4, 5)
    axc.set_xlabel(r'$v$ across the line (deg)'); axc.set_ylabel('signal / peak of cut')
    axc.yaxis.set_major_locator(ticker.LogLocator(numticks=7))
    axc.legend(loc='lower right', fontsize=7.4, handlelength=1.8, borderaxespad=0.2)
    
    fs.letter(axs[0], 'a', dx=-0.045, dy=0.035); fs.letter(axs[1], 'b', dx=-0.012, dy=0.035); fs.letter(axc, 'c', dx=-0.05, dy=0.035)
    fs.save(fig, 'fig2_focused_maps', OUT); plt.close(fig)


# ----------------------------------------------------------------------------- Fig. 3
DTH_PLANAR = 99.4     # |d theta/d ln r| (deg) planar 2lambda reference layout (beam_results.md Sec. 3a)
def fig3():
    sf = rd('scan_focus.csv'); sj = rd('scan_jitter.csv')
    fig = plt.figure(figsize=(fs.W2, 11.6*fs.CM))
    ax1 = fig.add_axes([0.075, 0.585, 0.38, 0.36]); ax2 = fig.add_axes([0.585, 0.585, 0.40, 0.36])
    ax3 = fig.add_axes([0.235, 0.085, 0.22, 0.365]); ax4 = fig.add_axes([0.585, 0.085, 0.40, 0.365])
    # (a) focusing bias vs waist, planar reference layout, Theta3 = 10 deg
    foc = sf[(sf.group == 'focus') & (sf.Th3_deg == 10)].sort_values('w12_lam')
    ax1.axhline(0, color=C['grey'], lw=0.6)
    ax1.plot(foc.w12_lam, foc.bias_deg, '-o', color=C['c1'], ms=3.5, label='exact vector beams')
    mod = sf[sf.group == 'model']
    for mdl, mk, lb, fx in (('exact/paraxial', 's', 'transverse-only fields', 0.93), ('irl/paraxial', 'D', 'infinite Rayleigh length', 1.07)):
        mm = mod[mod.model == mdl]
        ax1.plot(mm.w12_lam*fx, mm.bias_deg, mk, mfc='white', mec=C['absy'], ms=4, mew=1.0, ls='none', label=lb)
    zj = {e['case']: e for e in json.load(open(os.path.join(DATA, 'opal_zero.json')))}
    w_f2 = 2*2/np.pi     # f/2 waist in units of lambda (w = 2 lambda f#/pi)
    ax1.plot(w_f2, zj['opal1c']['v_roots_deg'][0], '*', color=C['c1'], ms=8, mec='white', mew=0.4, ls='none', label='OPAL cone, all beams f/2')
    ax1.set_xscale('log'); ax1.set_xlim(0.8, 40); ax1.set_ylim(-2.05, 0.6)
    ax1.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, p: f'{x:g}'))
    ax1.set_xlabel(r'waist of beams 1, 2  $w_{12}/\lambda$'); ax1.set_ylabel('zero shift from plane wave (deg)')
    ax1.legend(loc='lower right', fontsize=8, handlelength=1.4, borderaxespad=0.2)
    ax1.set_title('Focusing shifts the zero; only vector beams show it', fontsize=9)
    # (b) spectral tilt
    tw = rd('B_theta0_vs_omega4.csv')
    ax2.axhline(0, color=C['grey'], lw=0.6)
    ax2.plot(tw.dw_over_sigma, tw.theta0_deg - tw.theta0_deg[tw.dw_over_sigma == 0].iloc[0], '-o', color=C['c1'], ms=3, mfc='white', label=r'planar, $w_{12}=2\lambda$')
    o = zj['opal1c']; v0 = o['v_roots_deg'][0]
    ax2.plot([-2, 0, 2], [o['v_roots_w-2s'][0]-v0, 0, o['v_roots_w+2s'][0]-v0], '-*', color=C['c1'], ms=7, mec='white', mew=0.4, label='OPAL cone, f/2')
    ax2.axhspan(-1, 1, color=C['light'], alpha=0.35, lw=0)
    ax2.text(3.05, -0.93, r'$\pm$1% change of $r$', fontsize=8, ha='right', va='bottom', color=C['absy'])
    ax2.set_xlim(-3.2, 3.2); ax2.set_ylim(-1.15, 1.45)
    ax2.set_xlabel(r'signal-frequency offset $(\omega_4-\omega_{4,0})/\sigma_\omega$'); ax2.set_ylabel('zero position change (deg)')
    ax2.legend(loc='upper right', fontsize=8, handlelength=1.6, borderaxespad=0.1)
    ax2.set_title('Bandwidth tilts the line across frequency', fontsize=9)
    # (c) deterministic nuisance shifts in ln r units (planar reference layout; base 2lambda/10deg/25 fs)
    base = sf[sf.label == 'w12=2.0lam Th3=10'].theta_min_deg.iloc[0]
    det = rd('B_detector_resolution.csv')
    items = [('pulse-energy ratios changed', sf[sf.group == 'energy'].theta_min_deg.sub(base).abs().max()),
             ('polarization impurity 10⁻²', sj[sj.label == 'eta1=0.01'].theta_min_deg.iloc[0]-base),
             ('beam-3 delay 10 fs', sj[sj.label == 't3=10.0fs'].theta_min_deg.iloc[0]-base),
             ('beam-1 delay 10 fs', sj[sj.label == 't1=10.0fs'].theta_min_deg.iloc[0]-base),
             ('beam-3 offset 0.25w, in plane', sj[sj.label == 'x3_inplane=0.25w12'].theta_min_deg.iloc[0]-base),
             ('beam-3 offset 0.25w, normal', sj[sj.label == 'x3_y=0.25w12'].theta_min_deg.iloc[0]-base),
             ('beam-1 offset 0.25w, in plane', sj[sj.label == 'x1_x=0.25w12'].theta_min_deg.iloc[0]-base),
             ('beam-1 offset 0.25w, normal', sj[sj.label == 'x1_y=0.25w12'].theta_min_deg.iloc[0]-base),
             ('detector blur σ = 1°', det[det.det_sigma_deg == 1.0].shift_deg.iloc[0]),
             ('1% change of $r$', 0.01*DTH_PLANAR)]
    floor = 1e-6
    for i, (lb, dth) in enumerate(items):
        val = abs(dth)/DTH_PLANAR
        ref = lb.startswith('1%')
        col = C['bi'] if ref else C['c1']
        if val < floor:
            ax3.plot(floor, i, marker='<', color=col, ms=4.5, ls='none'); ax3.text(floor*1.6, i, '0 (parity)' if 'polar' in lb else '0 (exact)', fontsize=8, va='center', color=col)
        else:
            ax3.plot([floor, val], [i, i], color=C['light'], lw=0.8, zorder=1); ax3.plot(val, i, 'o', color=col, ms=4, zorder=2)
    ax3.set_yticks(range(len(items))); ax3.set_yticklabels([s for s, _ in items], fontsize=8)
    ax3.set_xscale('log'); ax3.set_xlim(5e-7, 0.05); ax3.set_ylim(-0.6, len(items)-0.4)
    ax3.set_xlabel(r'zero shift in units of $\ln r$')
    ax3.set_title('Deterministic nuisances are second order', fontsize=9, loc='left', x=-0.9)
    # (d) jitter ensemble, OPAL cone, full-template fit (sensitivity track; 8 realizations)
    jr = rd('jitter_results.csv')
    for pre, col, mk, lb in (('sd0.3', C['c1'], 'o', r'0.3 µm, 5 fs rms'), ('sd0.6', C['absy'], 's', r'0.6 µm, 10 fs rms')):
        jj = jr[jr.case.str.startswith(pre)]
        ax4.plot(jj.K_rel, 100*jj.bias_lnr, mk, color=col, ms=4.5, ls='none', label=lb)
    ax4.axhline(0, color=C['grey'], lw=0.6)
    ax4.set_xlabel(r'relative yield $K$ of the jittered shot'); ax4.set_ylabel(r'template-fit bias in $\ln r$ (%)')
    ax4.set_xlim(0, 0.85); ax4.set_ylim(-3.0, 0.4)
    ax4.legend(loc='lower right', fontsize=8, handlelength=1.2, borderaxespad=0.2)
    ax4.set_title('Jitter biases a full-template fit one-sidedly', fontsize=9)
    fs.letter(ax1, 'a', dx=-0.055, dy=0.012); fs.letter(ax2, 'b', dx=-0.06, dy=0.012)
    fig.text(0.008, 0.475, 'c', fontsize=10, fontweight='bold'); fs.letter(ax4, 'd', dx=-0.06, dy=0.012)
    fs.save(fig, 'fig3_robustness', OUT); plt.close(fig)


# ----------------------------------------------------------------------------- Fig. 4
DLNR_RATIO = abs(4*(4/7)/((4/7)**2 - 1))      # |d ln(N_perp/N_par)/d ln r| = 3.394 (Karbstein 2022 Eq. 5)
def fig4():
    fb = pd.read_csv(os.path.join(DER, 'fisher_vs_background.csv'))
    st = rd('sensitivity_tables.csv'); rt = rd('reconciliation_tables.csv')
    fig = plt.figure(figsize=(fs.W2, 6.6*fs.CM))
    ax1 = fig.add_axes([0.075, 0.17, 0.36, 0.72]); ax2 = fig.add_axes([0.70, 0.17, 0.285, 0.72])
    x = np.logspace(-3, 3, 200)
    for v, col in (('1c', C['c1']), ('3c', C['c3'])):
        for res, ls in ((False, '-'), (True, (0, (3, 1.5)))):
            ff = fb[(fb.variant == v) & (fb.spectrally_resolved == res) & (fb.B_over_S > 0)]
            ax1.plot(ff.B_over_S, ff.sigma_lnr_sqrtS, color=col, ls=ls, lw=1.5 if not res else 1.0)
    ax1.plot(x, np.sqrt(1 + x*(1+1/19))/DLNR_RATIO, color=C['ratio'], lw=1.5)
    ax1.plot(x, np.sqrt(1 + x)/2.667, color=C['absy'], lw=1.1, ls=(0, (1, 1.2)))
    ax1.text(2e-3, 0.075, 'dark line, one-colour', color=C['c1'], fontsize=8)
    ax1.text(2e-3, 0.0335, 'dark line, three-colour', color=C['c3'], fontsize=8)
    ax1.text(2e-3, 0.225, r'polarization ratio ($N_\perp$ photons)', color=C['ratio'], fontsize=8)
    ax1.text(2e-3, 0.78, 'absolute yield (statistics only)', color=C['absy'], fontsize=8)
    # operating points (B1 gated background, beam-code yields, omega-integrated)
    for v, col in (('1c', C['c1']), ('3c', C['c3'])):
        row = rt[(rt.facility.str.startswith('ELI')) & (rt.variant == v) & (rt.yields == 'beam-code yields') & (rt.detection == 'omega-integrated') & (rt.focusing_bias.str.startswith('focusing bias modelled'))].iloc[0]
        bs_ = row.B/row.S_det; ff = fb[(fb.variant == v) & (~fb.spectrally_resolved) & (fb.B_over_S > 0)]
        y = np.interp(np.log(bs_), np.log(ff.B_over_S), ff.sigma_lnr_sqrtS)
        ax1.plot(bs_, y, 'o', ms=5, mfc='white', mec=col, mew=1.3, zorder=5)
    ax1.set_xscale('log'); ax1.set_yscale('log'); ax1.set_xlim(1e-3, 1e3); ax1.set_ylim(0.03, 4)
    ax1.yaxis.set_major_formatter(ticker.FuncFormatter(lambda y, p: f'{y:g}'))
    ax1.set_xlabel('background / signal in the analysed channel'); ax1.set_ylabel(r'$\sigma(\ln r)\,\sqrt{N_{\rm sig}}$')
    ax1.set_title('Information per detected photon', fontsize=9)
    ax1.text(0.98, 0.04, 'lower = better', transform=ax1.transAxes, fontsize=8, ha='right', color=C['grey'])
    # (b) shots for 1% on r, published geometries; values from the tables
    def rat(nm, sysl):
        return st[(st.method.str.startswith('(ii)')) & (st.facility.str.contains(nm, regex=False)) & (st.systematic == sysl)]['shots_1%'].iloc[0]
    dl = rt[(rt.variant == '3c') & (rt.focusing_bias.str.startswith('focusing bias modelled'))]
    eli = dl[dl.facility.str.startswith('ELI')]['shots_1%']; opal = dl[dl.facility.str.startswith('NSF')]['shots_1%']
    candA = st[(st.method.str.startswith('(A)')) & (st.background == 'Smax=1e-3/shot, B=0') & (st.systematic.str.startswith('+5%'))]['shots_1%'].iloc[0]
    rows = [('dark line, ELI-NP, three-colour', eli.min(), eli.max(), C['c3']),
            ('dark line, OPAL, three-colour', opal.min(), opal.max(), C['c3']),
            ('ratio, idealized, B = 0', rat('zero background', '+2% perp/par efficiency calibration'), None, C['ratio']),
            ('ratio, idealized, purity-limited B', rat('Karbstein 2022 idealized (10 J', '+2% perp/par efficiency calibration'), None, C['ratio']),
            ('ratio, HIBEF LoI (f/1)', rat('LoI best current', '+2% perp/par efficiency calibration'), None, C['ratio']),
            ('ratio, HIBEF 2026 backgrounds', rat('demonstrated 2026', '+2% perp/par efficiency calibration'), None, C['ratio']),
            ('XFEL null scan (App. D)', candA, None, C['candA']),
            ('absolute yield, 30% calibration', np.inf, None, C['absy'])]
    rows = rows[::-1]
    for i, (lb, lo, hi, col) in enumerate(rows):
        if np.isinf(lo):
            ax2.plot(3e18, i, marker='>', color=col, ms=5); ax2.text(1.2e18, i+0.38, 'never', fontsize=8, ha='right', color=col)
            continue
        if hi is not None and hi > lo:
            ax2.plot([lo, hi], [i, i], color=col, lw=3.5, solid_capstyle='round', alpha=0.9)
        else:
            ax2.plot(lo, i, 'o', color=col, ms=5)
    ax2.set_yticks(range(len(rows))); ax2.set_yticklabels([r[0] for r in rows], fontsize=8)
    ax2.set_xscale('log'); ax2.set_xlim(30, 1e19); ax2.set_ylim(-0.6, len(rows)-0.4)
    ax2.set_xticks([1e2, 1e6, 1e10, 1e14, 1e18]); ax2.xaxis.set_minor_locator(ticker.NullLocator())
    ax2.set_xlabel('shots for 1% on $r$')
    ax2.set_title('Shots needed, published geometries', fontsize=9)
    fs.letter(ax1, 'a', dx=-0.05, dy=0.012); fig.text(0.445, 0.905, 'b', fontsize=10, fontweight='bold')
    fs.save(fig, 'fig4_information', OUT); plt.close(fig)


# ----------------------------------------------------------------------------- Fig. 5
def fig5():
    st = rd('sensitivity_tables.csv'); rt = rd('reconciliation_tables.csv')
    fig = plt.figure(figsize=(fs.W1, 7.4*fs.CM))
    ax = fig.add_axes([0.40, 0.15, 0.57, 0.80])
    facs = [('NSF OPAL (design, 2x25 PW)', 'OPAL (design)'), ('ELI-NP HPLS (2x10 PW)', 'ELI-NP 2×10 PW'),
            ('ELI-Beamlines L4 ATON (10 PW)', 'ELI-BL L4 (10 PW)'), ('Apollon (10 PW goal)', 'Apollon (goal)'),
            ('CoReLS (4 PW)', 'CoReLS (4 PW)'), ('ZEUS (3 PW)', 'ZEUS (3 PW)'), ('Apollon (F1 demonstrated 2 PW)', 'Apollon (2 PW, F1)'),
            ('HIBEF ReLaX (all-optical ref.)', 'HIBEF ReLaX')][::-1]
    for i, (fk, lb) in enumerate(facs):
        for v, var, col, dy in (('3c', 'three-colour (3w signal)', C['c3'], 0.17), ('1c', 'one-colour', C['c1'], -0.17)):
            r_ = rt[(rt.facility == fk) & (rt.variant == v) & (rt.focusing_bias.str.startswith('focusing bias modelled'))]
            if len(r_):
                lo, hi = r_['shots_1%'].min(), r_['shots_1%'].max()
                ax.plot([lo, hi], [i+dy, i+dy], color=col, lw=3.2, solid_capstyle='round')
                if v == '3c':
                    hh = r_['hours_1%']; ax.text(hi*2.2, i+dy, f'{hh.min():.0f}–{hh.max():.0f} h', fontsize=8, va='center', color=col)
            else:
                s_ = st[(st.method.str.startswith('(i)')) & (st.facility == fk) & (st.variant == var) & (st.background.str.startswith('B1')) & (st.systematic.str.startswith('+jitter'))]
                ax.plot(s_['shots_1%'].iloc[0], i+dy, 'o', color=col, ms=4)
    ax.set_yticks(range(len(facs))); ax.set_yticklabels([f[1] for f in facs], fontsize=8)
    ax.set_xscale('log'); ax.set_xlim(30, 1e16); ax.set_ylim(-0.6, len(facs)-0.4)
    ax.xaxis.set_major_locator(ticker.LogLocator(numticks=6)); ax.xaxis.set_minor_locator(ticker.NullLocator())
    ax.set_xlabel('shots for 1% on $r$ (gated background)')
    ax.text(1e16, len(facs)-0.75, 'three-colour', color=C['c3'], fontsize=8, ha='right')
    ax.text(1e16, len(facs)-1.25, 'one-colour', color=C['c1'], fontsize=8, ha='right')
    fs.save(fig, 'fig5_facilities', OUT); plt.close(fig)


# ----------------------------------------------------------------------------- Fig. A1
def figA1():
    bm = rd('benchmark_gkk2022.csv'); bm = bm[bm.grid.str.startswith('dth=0.05')]
    fig = plt.figure(figsize=(fs.W2, 6.4*fs.CM))
    ax1 = fig.add_axes([0.125, 0.18, 0.215, 0.62]); ax2 = fig.add_axes([0.48, 0.18, 0.16, 0.62]); ax3 = fig.add_axes([0.745, 0.18, 0.24, 0.72])
    lab = [f"{int(t)}°, μ={m:g}" for t, m in zip(bm.thcol, bm.mu)]
    y = np.arange(len(bm))[::-1]
    ax1.plot(bm.ref_Nsig, y, 'o', mfc='white', mec=C['absy'], ms=6, mew=1.1, label='Gies–Karbstein–Klar (2022)')
    ax1.plot(bm.Nsig_disc, y, 'o', color=C['c1'], ms=3.2, label='this work')
    for yy, a, b in zip(y, bm.Nsig_disc, bm.ref_Nsig):
        ax1.text(a*1.35, yy, f'{100*(a/b-1):+.2f}%', fontsize=8, va='center', color=C['c1'])
    ax1.set_yticks(y); ax1.set_yticklabels(lab, fontsize=8); ax1.set_xscale('log'); ax1.set_xlim(0.15, 30)
    ax1.set_ylim(-0.6, len(bm)-0.1)
    ax1.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, p: f'{x:g}'))
    ax1.set_xlabel('discernible signal photons / shot'); ax1.legend(loc='upper center', fontsize=8, bbox_to_anchor=(0.40, 1.30), handletextpad=0.2, ncol=1)
    rb = rd('reconciliation_beam.csv')
    tab = [('OPAL Table I', 2097, C['absy']), ('vector beams', 2153, C['c1']), ('transverse-only', 2212, C['grey']), ('independent MC code', 1992, C['c3'])]
    for i, (lb, val, col) in enumerate(tab[::-1]):
        ax2.plot(val, i, 'o', color=col, ms=5)
    ax2.axvline(2097, color=C['light'], lw=0.8, zorder=0)
    ax2.set_yticks(range(len(tab))); ax2.set_yticklabels([t[0] for t in tab[::-1]], fontsize=8)
    ax2.set_xlim(1900, 2300); ax2.set_ylim(-0.6, len(tab)-0.4); ax2.set_xticks([1950, 2100, 2250])
    ax2.set_xlabel('signal photons / shot')
    # (c) ALP reach (consistency check)
    al = pd.read_csv(os.path.join(DER, 'alp_reach.csv'))
    for f, col, lb in (('CAST.txt', C['absy'], 'CAST'), ('PVLAS.txt', C['grey'], 'PVLAS'), ('SAPPHIRES.txt', C['candA'], 'SAPPHIRES')):
        L = np.loadtxt(os.path.join(DATA, f)); ax3.plot(L[:, 0], L[:, 1], color=col, lw=1.0)
        ax3.text(*{'CAST.txt': (1.3e-3, 1.4e-11), 'PVLAS.txt': (1.3e-3, 2.5e-8), 'SAPPHIRES.txt': (0.45, 1.2e-7)}[f], lb, fontsize=8, color=col)
    for (case, g), col, ls in zip(al.groupby('case', sort=False), (C['c3'], C['c3']), ('-', (0, (3, 1.5)))):
        ax3.plot(g.m_eV, g.g_GeVinv, color=col, ls=ls, lw=1.4)
    ax3.text(1.3e-3, 2.0e-5, 'dark line (this work)', fontsize=8, color=C['c3'])
    ax3.set_xscale('log'); ax3.set_yscale('log'); ax3.set_xlim(1e-3, 1e2); ax3.set_ylim(5e-12, 1e-3)
    ax3.set_xlabel(r'pseudoscalar mass $m_a$ (eV)'); ax3.set_ylabel(r'$g_{a\gamma\gamma}$ (GeV$^{-1}$)')
    fig.text(0.008, 0.93, 'a', fontsize=10, fontweight='bold'); fig.text(0.36, 0.93, 'b', fontsize=10, fontweight='bold'); fs.letter(ax3, 'c', dx=-0.06, dy=0.01)
    fs.save(fig, 'figA1_benchmarks_bsm', OUT); plt.close(fig)

FIGS = {'fig1': fig1, 'fig2': fig2, 'fig3': fig3, 'fig4': fig4, 'fig5': fig5, 'figA1': figA1}

if __name__ == '__main__':
    fs.apply()
    todo = sys.argv[1:] or list(FIGS)
    for k in todo:
        FIGS[k](); print('wrote', k)
