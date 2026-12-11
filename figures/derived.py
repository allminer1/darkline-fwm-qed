"""derived.py -- quantities recomputed from the saved maps/tables for the manuscript figures.

Run from pkg/figures:  python derived.py
Writes (to ../data/derived/):
  fisher_vs_background.csv  sigma(ln r)*sqrt(S) vs flat background B/S on the OPAL cone (1c/3c,
                            omega-integrated / spectrally resolved); normalization K and background
                            level profiled; recomputed from opal_fisher_maps.npz (same estimator as
                            code/beam/opal_fisher.py; B=0 rows reproduce opal_fisher.csv).
  pw_zero_vs_r.csv          plane-wave zero azimuth chi0 on the OPAL cone vs r/r_QED (1c, 3c), from the
                            covariant vertex in code/beam/beam_sim.py (as in code/beam/opal_pw.py).
  alp_reach.csv             95% CL pseudoscalar coupling vs mass for two projected sigma(ln r) values,
                            using sensitivity.alp_limit (code/sensitivity), sqrt(s) of the ELI-NP 3c case.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path += [os.path.join(HERE, '..', 'code', 'beam'), os.path.join(HERE, '..', 'code', 'sensitivity')]
import numpy as np, pandas as pd
from scipy.integrate import simpson
from scipy.optimize import brentq

DATA = os.path.join(HERE, '..', 'data'); OUT = os.path.join(DATA, 'derived'); os.makedirs(OUT, exist_ok=True)


def fisher_vs_background():
    import beam_sim as bs
    d = np.load(os.path.join(DATA, 'opal_fisher_maps.npz')); AG = d['AG']
    dO = (AG[1]-AG[0])**2/(1+AG[:, None]**2+AG[None, :]**2)**1.5
    ang = np.degrees(np.arctan(np.sqrt(AG[:, None]**2+AG[None, :]**2))); inside = ang <= 30
    r = bs.C1_QED/bs.C2_QED; c2 = bs.C2_QED
    rows = []
    for v in ('1c', '3c'):
        W = d[f'W_{v}']; S10 = d[f'{v}_S10']; S01 = d[f'{v}_S01']
        S = c2*(r*S10+S01); dS = c2*r*S10
        pre = (W**2/(2*np.pi)**3)[:, None, None]
        dens = pre*np.abs(S)**2; ddens = pre*2*np.real(np.conj(S)*dS)
        dWg = np.gradient(W)[:, None, None]
        for resolved in (False, True):
            if resolved:
                mu = (dens*dWg*dO)[:, inside].ravel(); jr = (ddens*dWg*dO)[:, inside].ravel()
                flat = (np.ones_like(dens)*dWg*dO)[:, inside].ravel()
            else:
                mu = (simpson(dens, x=W, axis=0)*dO)[inside]; jr = (simpson(ddens, x=W, axis=0)*dO)[inside]
                flat = dO[inside].copy()
            flat = flat/flat.sum(); N = mu.sum()
            for BS in np.r_[0.0, np.logspace(-3, 3, 37)]:
                bk = BS*N*flat; lam = mu+bk
                J = [jr, mu] + ([N*flat] if BS > 0 else [])
                J = np.array(J); F = (J/lam)@J.T
                cov = np.linalg.inv(F)
                rows.append(dict(variant=v, spectrally_resolved=resolved, B_over_S=BS, N_o_per_shot=N,
                                 sigma_lnr_sqrtS=np.sqrt(cov[0, 0]*N)))
    df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, 'fisher_vs_background.csv'), index=False)
    return df


def pw_zero_vs_r():
    import beam_sim as bs
    X = np.array([1., 0, 0]); unit = bs.unit
    ipol = lambda n: unit(np.cross(X, n)); opol = lambda n: np.cross(n, ipol(n))

    def amp(phi, chi3, w12, w3, c1, c2):
        n1 = np.array([np.cos(phi), np.sin(phi), 0]); n2 = np.array([np.cos(phi), -np.sin(phi), 0])
        P = w12*(n1+n2); E = 2*w12
        psi = np.arccos((P@P+w3**2-(E-w3)**2)/(2*np.linalg.norm(P)*w3))
        n3 = np.array([np.cos(psi), np.sin(psi)*np.cos(chi3), np.sin(psi)*np.sin(chi3)])
        k1, k2, k3 = w12*n1, w12*n2, w3*n3; k4 = k1+k2-k3; n4 = unit(k4)
        return bs.planewave_vertex(c1, c2, k1, ipol(n1), k2, ipol(n2), k3, opol(n3), k4, opol(n4)).real
    rows = []
    cases = {'1c': (np.radians(71.5), 1.0, 1.0), '3c': (np.radians(57.0), 2.0, 1.0)}
    ch = np.radians(np.linspace(0.01, 89.99, 1800))
    for lab, (phi, w12, w3) in cases.items():
        for x in np.linspace(0.90, 1.10, 201):
            c1 = bs.C1_QED*x; c2 = bs.C2_QED
            v = np.array([amp(phi, c, w12, w3, c1, c2) for c in ch])
            idx = np.where(np.diff(np.sign(v)) != 0)[0]
            zs = [np.degrees(brentq(lambda c: amp(phi, c, w12, w3, c1, c2), ch[i], ch[i+1])) for i in idx]
            rows.append(dict(variant=lab, r_over_rQED=x, chi0_deg=(min(zs) if zs else np.nan), n_zeros=len(zs)))
    df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, 'pw_zero_vs_r.csv'), index=False)
    return df


def alp_reach():
    cwd = os.getcwd(); os.chdir(DATA)          # sensitivity.py loads darkline_maps.npz at import
    try:
        import sensitivity as se
    finally:
        os.chdir(cwd)
    # sqrt(s) of the ELI-NP three-colour configuration: two 2w beams (0.81 um) at half-angle 57 deg about x
    om = 1.239841984/0.81; w12 = 2*om; phi = np.radians(57.)
    s = 2*w12**2*(1-np.cos(2*phi))
    bsm = pd.read_csv(os.path.join(DATA, 'reconciliation_bsm.csv'))
    pick = {'ELI-NP 1000 shots, with floors': bsm[(bsm.facility.str.startswith('ELI')) & (bsm.detection == 'omega-integrated') & (bsm.focusing_bias.str.startswith('focusing bias modelled')) & (bsm['mode'] == 'with floors')].sigma_lnr.iloc[0],
            'OPAL 3000 shots, stat. only': bsm[(bsm.facility.str.startswith('NSF')) & (bsm.detection == 'omega-integrated') & (bsm['mode'] == 'stat only')].sigma_lnr.iloc[0]}
    rows = []
    for lab, sig in pick.items():
        for m in np.logspace(-3, 3, 61):
            g = se.alp_limit(m, s, sig)                        # eV^-1
            rows.append(dict(case=lab, sigma_lnr=sig, sqrt_s_eV=np.sqrt(s), m_eV=m, g_GeVinv=g*1e9))
    df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, 'alp_reach.csv'), index=False)
    return df


if __name__ == '__main__':
    f = fisher_vs_background(); print(f[f.B_over_S == 0].round(4).to_string())
    z = pw_zero_vs_r(); print(z[np.isclose(z.r_over_rQED, 1.0)].to_string())
    a = alp_reach(); print(a[np.isclose(a.m_eV, 1.0)].to_string())
