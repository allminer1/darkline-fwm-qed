"""sensitivity.py -- detection/background model, equal-footing method comparison and BSM reach
for the FWM 'dark-line' observable (zero of the ii->oo stimulated four-wave-mixing amplitude at
t^2+u^2 = r s^2, r=c1/c2), the published polarization-ratio method, and the absolute-yield method.

Inputs: darkline_maps.npz (vector angular-spectrum Monte-Carlo amplitude maps produced by
darkline_lib.amp_maps; 1c = one-colour OPAL-cone geometry, 3c = three-colour), jitter_maps.npz,
facility_yields.csv (per-facility QED yields from the same model), limits/*.txt (AxionLimits).
Run:  python sensitivity.py   -> sensitivity_tables.csv, method_comparison.png, bsm_reach.png
All yields are PROVISIONAL (semi-analytic Gaussian angular-spectrum model, benchmarked against
OPAL Table I to 5%), pending the full beam-simulation track.
"""
import os, sys, json
sys.path.append(os.getcwd())
import numpy as np, pandas as pd
import sensitivity_core as sc, darkline_lib as dl
from scipy.optimize import brentq

# ----------------------------------------------------------------------------- maps
Z = np.load('darkline_maps.npz')
MAPS = {'1c': dict(A=Z['MD_A'], ag=Z['MD_ag'], ks=Z['MD_ks']), '3c': dict(A=Z['MT_A'], ag=Z['MT_ag'], ks=Z['MT_ks'])}

def fisher_map(M, c1=sc.c1Q, c2=sc.c2Q, analyzer='o', bfrac=0.0, res_deg=0.0, dl_=0.02):
    """sigma(ln r)*sqrt(N_sig) for a photon map with overall normalization profiled and a flat
    background (B = bfrac * N_sig spread uniformly over the mapped solid angle) with fitted level."""
    m0 = dl.counts(M, c1, c2, analyzer, res_deg); N = m0.sum()
    dm = (dl.counts(M, c1*np.exp(dl_), c2, analyzer, res_deg) - dl.counts(M, c1*np.exp(-dl_), c2, analyzer, res_deg))/(2*dl_)
    dO = dl.solid(M); flat = dO/dO.sum()
    lam = m0 + bfrac*N*flat
    G = [dm.ravel(), m0.ravel()] + ([(N*flat).ravel()] if bfrac > 0 else [])
    G = np.array(G); F = (G/lam.ravel())@G.T
    return np.sqrt(N*np.linalg.inv(F)[0, 0])

# ----------------------------------------------------------------------------- inputs
DLNR_DLNR_RATIO = 4*(4/7)/((4/7)**2 - 1)          # d ln(N_perp/N_par)/d ln r at phi=pi/4 = -3.394
ALPHA = sc.alpha
TWO_LOOP = np.log((1+40*ALPHA/(9*np.pi))/(1+1315*ALPHA/(252*np.pi)))   # Karbstein PRL 129 (2022) Eq.(2)
MC_FACTOR = 1.15        # toy-MC / Fisher ratio for sigma found at >=200 signal photons (B/S=10, 30% K jitter)
ETA = {'1c': 0.9*0.8*0.6, '3c': 0.9*0.8*0.5}   # analyzer x collection x QE (sCMOS ~0.6 @800nm; 4H-SiC >0.5 @300nm)
BKG = {  # detected background photons per shot inside the mapped signal region (after analyzer)
    'B0_ideal': {'1c': 0.0, '3c': 0.0},
    'B1_gated(CALA co-timed ~20)': {'1c': 0.5*20, '3c': 0.5*20*1e-3},
    'B2_ungated(CALA static 1e5)': {'1c': 0.5*1e5, '3c': 0.5*1e5*1e-3},
}

def load_facilities():
    return pd.read_csv('facility_yields.csv')

def shots_needed(sig_per_shot, target, floor=0.0):
    if floor >= target: return np.inf
    return (sig_per_shot**2)/(target**2 - floor**2)

# ----------------------------------------------------------------------------- method (ii): ratio
RATIO_SCEN = [  # name, S_perp, B_perp, Fano_perp, S_par, B_par, Fano_par, rate_Hz, source
    ('HIBEF demonstrated 2026', 2.90e-7, 0.4636, 1.97, 2.90e-7*121/9, 7193., 1.0, 0.5,
     'arXiv:2611.04531: S_perp shot-avg 2.90e-7, B_perp 0.4636/shot (Fano 1.97), par-channel 7193/shot'),
    ('HIBEF LoI best current f/1', 6.2e-4, 1e-11*2e11*0.014, 1.0, 6.2e-4*121/9, 6.5e-8*2e11*0.014, 1.0, 1.0,
     'arXiv:2405.18063 Eq.(24)-(29): N_perp=6.2e-4 (f/1), purity 1e-11, losses 0.014; B_par: dark-field leakage 6.5e-8 (2611.04531)'),
    ('Karbstein 2022 idealized (10 J, f/1)', 8.0, 1e-11*8.26e11, 1.0, 107., 6.5e-8*8.26e11, 1.0, 1.0,
     'PRL 129,061802 Eq.(8): N_perp~8, N_par~107/shot; B_perp purity 1e-11; B_par dark-field 6.5e-8'),
    ('Karbstein 2022 idealized, zero background', 8.0, 0.0, 1.0, 107., 0.0, 1.0, 1.0, 'as above, B=0'),
]
def ratio_sigma(Sp, Bp, Fp, Sa, Ba, Fa, off_ratio=19):
    v = (Sp + Fp*Bp*(1+1/off_ratio))/Sp**2 + (Sa + Fa*Ba*(1+1/off_ratio))/Sa**2
    return np.sqrt(v)/abs(DLNR_DLNR_RATIO)

# ----------------------------------------------------------------------------- method (iii): absolute yield
def dlnN_dlnr_opal():
    phi = np.radians(71.5)
    N1 = np.array([np.cos(phi), np.sin(phi), 0]); N2 = np.array([np.cos(phi), -np.sin(phi), 0]); N3 = np.array([np.sin(np.radians(18.5)), 0, np.cos(np.radians(18.5))])
    N4 = np.array([np.cos(phi), 0, -np.sin(phi)])
    def pol(n, xi):
        e1 = sc.unit(np.cross(np.cross([0, 0, 1.], n), n)); e2 = sc.unit(np.cross([0, 0, 1.], n)); return np.cos(xi)*e1 + np.sin(xi)*e2
    es = [pol(N1, np.radians(315)), pol(N2, np.radians(135)), pol(N3, np.radians(45))]
    u, v = sc.basis_perp(N4)
    A = np.array([[sc.plane_amp(N1, es[0], N2, es[1], N3, es[2], N4, p, c1, c2) for p in (u, v)] for c1, c2 in ((1, 0), (0, 1))])
    tot = lambda c1, c2: np.sum(np.abs(c1*A[0] + c2*A[1])**2)
    h = 1e-4
    return (np.log(tot(sc.c1Q*np.exp(h), sc.c2Q)) - np.log(tot(sc.c1Q*np.exp(-h), sc.c2Q)))/(2*h)

# ----------------------------------------------------------------------------- candidate A (XFEL + 2 optical)
def candA_sigma_per_shot(Smax, B, r=4/7, deltas=np.radians(np.linspace(2, 60, 59))):
    """Null scan in Sigma=alpha1+alpha2 (two settings Sigma0 +- delta, half the shots each);
    N(Sigma)=Smax*((1+r)cos S-(1-r))^2/(2r)^2 normalised to N(0)=Smax(QED: (11cosS-3)^2/64).
    Normalisation common to both settings (profiled). Returns best sigma(ln r) per shot and delta."""
    def N(S, rr): return Smax*((1+rr)*np.cos(S) - (1-rr))**2/((1+rr) - (1-rr))**2
    S0 = np.arccos((1-r)/(1+r)); best = (np.inf, None)
    for d in deltas:
        Ss = [S0-d, S0+d]; h = 1e-4
        g = [(np.log(N(S, r*np.exp(h))) - np.log(N(S, r*np.exp(-h))))/(2*h) for S in Ss]
        lam = [N(S, r) + B for S in Ss]; mu = [N(S, r) for S in Ss]
        # parameters (ln r, ln K): dmu/dlnr = mu*g ; dmu/dlnK = mu ; half the shots per setting
        F = sum(0.5*np.outer([m*gg, m], [m*gg, m])/l for m, gg, l in zip(mu, g, lam))
        s = np.sqrt(np.linalg.inv(F)[0, 0])
        if s < best[0]: best = (s, np.degrees(d))
    return best

def candA_bias(epsK, delta_deg, r=4/7):
    """ln r bias from a relative normalisation drift epsK between the two settings (B=0)."""
    d = np.radians(delta_deg); S0 = np.arccos((1-r)/(1+r))
    N = lambda S, rr: ((1+rr)*np.cos(S) - (1-rr))**2
    target = N(S0+d, r)*(1+epsK)/N(S0-d, r)
    f = lambda x: N(S0+d, r*np.exp(x))/N(S0-d, r*np.exp(x)) - target
    return brentq(f, -0.5, 0.5)

# ----------------------------------------------------------------------------- BSM translation
def zero_reff(s, c1fun, c2fun):
    """Zero of -c1(s) s^2 + c2(t) t^2 + c2(u) u^2 in cos(theta_CM) -> r_eff=(1+c0^2)/2."""
    f = lambda c: -c1fun(s)*s**2 + c2fun(-s*(1-c)/2)*(s*(1-c)/2)**2 + c2fun(-s*(1+c)/2)*(s*(1+c)/2)**2
    c0 = brentq(f, 0.0, 0.999999)
    return (1 + c0**2)/2

def alp_limit(m, s, sig_lnr, kind='pseudoscalar', z=1.96, frac_bw=0.065):
    """95%-CL coupling limit g (eV^-1) for a spin-0 particle of mass m (eV): |d ln r_eff| < z*sigma."""
    r0 = 4/7
    def dlnr(g):
        if kind == 'pseudoscalar':
            c2f = lambda Q2: sc.c2Q + g**2/(32*(m**2 - Q2)); c1f = lambda S: sc.c1Q
            return np.log(zero_reff(s, c1f, c2f)/r0)
        # scalar: s-channel, average 1/(m^2-s') over a Gaussian spread of s' (beam bandwidth)
        ss = s*(1 + frac_bw*np.linspace(-3, 3, 241)); w = np.exp(-0.5*np.linspace(-3, 3, 241)**2); w /= w.sum()
        prop = np.sum(w/(m**2 - ss + 1e-30*s))
        c1f = lambda S: sc.c1Q + g**2/32*prop; c2f = lambda Q2: sc.c2Q
        try: return np.log(zero_reff(s, c1f, c2f)/r0)
        except ValueError: return np.inf
    target = z*sig_lnr
    lo, hi = 1e-22, 1e-6
    for _ in range(200):
        mid = np.sqrt(lo*hi)
        try: v = abs(dlnr(mid))
        except ValueError: v = np.inf
        if v > target: hi = mid
        else: lo = mid
        if hi/lo < 1.001: break
    return np.sqrt(lo*hi)

def bi_limit(sig_lnr, z=1.96):
    """Born-Infeld: c1 = c1Q + x, c2 = c2Q + x, x = 1/(32 M^4) (OPAL Eq.19). Returns M_BI lower bound (eV)."""
    f = lambda y: np.log((sc.c1Q + y*sc.c2Q)/(sc.c2Q + y*sc.c2Q)) - np.log(4/7) - z*sig_lnr
    y = brentq(f, 0, 10, xtol=1e-14, rtol=1e-12)
    return (1/(32*y*sc.c2Q))**0.25


def build_tables():
    fac = load_facilities()
    jit = pd.read_csv('jitter_results.csv') if os.path.exists('jitter_results.csv') else None
    small = jit[jit.case.str.startswith('sd0.3')] if jit is not None else None
    Kmean = float(small.K_rel.mean()) if small is not None else 1.0
    floor_jit = float(np.sqrt((small.bias_lnr**2).mean())) if small is not None else 0.0
    targets = {'10%': 0.10, '1%': 0.01, '2-loop 3sigma (0.059%)': abs(TWO_LOOP)/3}
    rows = []
    # (i) dark line
    for _, f in fac.iterrows():
        for var in ('1c', '3c'):
            S = f[f'N_QED_{var}_o']*ETA[var]*Kmean
            for bname, bb in BKG.items():
                B = bb[var]
                sig_sqrtN = fisher_map(MAPS[var], bfrac=(B/S if S > 0 else 0), res_deg=1.0)*MC_FACTOR
                s1 = sig_sqrtN/np.sqrt(S) if S > 0 else np.inf
                for floor_lab, floor in (('stat only', 0.0), ('+jitter bias (0.3um/5fs)', floor_jit)):
                    row = dict(method='(i) dark-line position fit (FWM ii->oo, o-analyzer)', variant='one-colour' if var == '1c' else 'three-colour (3w signal)',
                               facility=f.facility, background=bname, S_det_per_shot=S, B_per_shot=B, sigma_lnr_per_shot=s1,
                               systematic=floor_lab, floor_lnr=floor, rate_Hz=f.rate_Hz)
                    Nmin = 20.0 if B < S else 200.0   # toy-MC: Fisher valid to ~15% above these signal counts
                    for tl, t in targets.items():
                        n = max(shots_needed(s1, t, floor), Nmin/S) if S > 0 else np.inf
                        row[f'shots_{tl}'] = n; row[f'hours_{tl}'] = n/f.rate_Hz/3600
                    rows.append(row)
    # (ii) ratio method (head-on XFEL + optical, Karbstein PRL 2022 Eq.5)
    for nm, Sp, Bp, Fp, Sa, Ba, Fa, rate, src in RATIO_SCEN:
        s1 = ratio_sigma(Sp, Bp, Fp, Sa, Ba, Fa)
        for floor_lab, floor in (('stat only', 0.0), ('+2% perp/par efficiency calibration', 0.02/abs(DLNR_DLNR_RATIO))):
            row = dict(method='(ii) polarization ratio N_perp/N_par (Karbstein 2022 Eq.5)', variant='head-on XFEL+optical', facility='EuXFEL-HIBEF: '+nm,
                       background=src, S_det_per_shot=Sp, B_per_shot=Bp, sigma_lnr_per_shot=s1, systematic=floor_lab, floor_lnr=floor, rate_Hz=rate)
            for tl, t in targets.items():
                n = shots_needed(s1, t, floor); row[f'shots_{tl}'] = n; row[f'hours_{tl}'] = n/rate/3600
            rows.append(row)
    # (iii) absolute yield: statistics negligible, floor = sigma_K/|dlnN/dlnr|, |dlnN/dlnr|=2.667 (flip channel)
    for sK in (0.30, 0.10):
        floor = sK/2.667
        row = dict(method='(iii) absolute yield (c2 fixed to QED)', variant='any geometry, |dlnN/dlnr|=2.667', facility='any',
                   background='stat. negligible', S_det_per_shot=np.nan, B_per_shot=np.nan, sigma_lnr_per_shot=0.0,
                   systematic=f'normalization known to {int(sK*100)}%', floor_lnr=floor, rate_Hz=np.nan)
        for tl, t in targets.items(): row[f'shots_{tl}'] = 1.0 if floor < t else np.inf; row[f'hours_{tl}'] = np.nan
        rows.append(row)
    # candidate A: XFEL + 2 optical, pump-polarization null (Bragg side peak)
    for Smax, B, lab in ((1e-5, 0.0, 'Smax=1e-5/shot, B=0 (Gaussian tails)'), (1e-3, 0.0, 'Smax=1e-3/shot, B=0'),
                         (1e-3, 7.2e3, 'Smax=1e-3/shot, B=7.2e3 (2026 dark-field leakage proxy)')):
        s1, d = candA_sigma_per_shot(Smax, B)
        for floor_lab, floor in (('stat only', 0.0), ('+5% normalization drift between settings', abs(candA_bias(0.05, max(d, 20))))):
            row = dict(method='(A) pump-polarization null scan (XFEL + 2 optical)', variant=f'two settings Sigma0+-{d:.0f} deg', facility='EuXFEL-HIBEF (1 Hz)',
                       background=lab, S_det_per_shot=Smax, B_per_shot=B, sigma_lnr_per_shot=s1, systematic=floor_lab, floor_lnr=floor, rate_Hz=1.0)
            for tl, t in targets.items():
                n = shots_needed(s1, t, floor); row[f'shots_{tl}'] = n; row[f'hours_{tl}'] = n/3600
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv('sensitivity_tables.csv', index=False)
    return df, Kmean, floor_jit

if __name__ == '__main__':
    df, Kmean, floor_jit = build_tables()
    print(df.shape, Kmean, floor_jit)
