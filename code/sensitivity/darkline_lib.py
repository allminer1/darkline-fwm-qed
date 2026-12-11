"""Dark-line geometry helpers (OPAL phase-matching cone, i/o polarizations about the CM boost axis x)."""
import numpy as np
import sensitivity_core as sc
from scipy.ndimage import gaussian_filter
X = np.array([1., 0, 0])
chi0 = np.radians(67.7923)
def opal_dirs(phi, chi3):
    n1 = np.array([np.cos(phi), np.sin(phi), 0]); n2 = np.array([np.cos(phi), -np.sin(phi), 0])
    n3 = np.array([np.cos(phi), np.sin(phi)*np.cos(chi3), np.sin(phi)*np.sin(chi3)])
    n4 = np.array([np.cos(phi), -np.sin(phi)*np.cos(chi3), -np.sin(phi)*np.sin(chi3)])
    return n1, n2, n3, n4
ipol = lambda n: sc.unit(np.cross(X, n))
opol = lambda n: np.cross(n, ipol(n))
def darkline_beams(W12, W3, lam_um=0.9, tau=20, fnum=2, phi=np.radians(71.5), chi3=chi0, jit=None):
    """W12: energy of each of beams 1,2 (J); W3: energy of beam 3 (J)."""
    om = 2*np.pi*sc.hbarc/(lam_um*1e-4); w = 2*lam_um*fnum/np.pi
    n1, n2, n3, n4 = opal_dirs(phi, chi3)
    Es = [sc.E0_from_I(sc.I_from_beam(W, w, tau)) for W in (W12, W12, W3)]
    jit = jit or [dict(), dict(), dict()]
    bs = [sc.make_beam(n1, ipol(n1), om, w, tau, Es[0], **jit[0]), sc.make_beam(n2, ipol(n2), om, w, tau, Es[1], **jit[1]),
          sc.make_beam(n3, opol(n3), om, w, tau, Es[2], **jit[2])]
    return bs, n4, om
def amp_maps(beams, n4c, om4, amax_deg=30, na=41, dk=0.2, nk=7, Ns=20000, seed=1):
    f10 = sc.FWM(*beams, c1=1., c2=0., Ns=Ns, seed=seed); f01 = sc.FWM(*beams, c1=0., c2=1., Ns=Ns, seed=seed)
    u, v = sc.basis_perp(n4c); A = np.tan(np.radians(amax_deg)); ag = np.linspace(-A, A, na); ks = np.linspace(om4-dk, om4+dk, nk)
    out = np.zeros((na, na, nk, 2, 2), complex)
    for i, a in enumerate(ag):
        for j, b in enumerate(ag):
            n = sc.unit(n4c + a*u + b*v); po = opol(n); pi_ = ipol(n)
            for ik, kk in enumerate(ks):
                k = kk*n
                for ip, p in enumerate((po, pi_)):
                    out[i, j, ik, 0, ip] = f10.amp(k, p); out[i, j, ik, 1, ip] = f01.amp(k, p)
    return dict(A=out, ag=ag, ks=ks, u=u, v=v, n4c=n4c)
def dNdO(M, c1, c2, analyzer='o'):
    A = c1*M['A'][..., 0, :] + c2*M['A'][..., 1, :]
    a2 = np.abs(A[..., 0])**2 if analyzer == 'o' else (np.abs(A[..., 1])**2 if analyzer == 'i' else np.sum(np.abs(A)**2, -1))
    ks = M['ks']; dk = ks[1]-ks[0]
    return np.sum(ks**3*a2/(16*np.pi**3)*dk, axis=-1)
def solid(M):
    ag = M['ag']; da = ag[1]-ag[0]; return da*da/(1+ag[:, None]**2+ag[None, :]**2)**1.5
def counts(M, c1, c2, analyzer='o', res_deg=0.0):
    dO = solid(M); da_deg = np.degrees(np.arctan(M['ag'][1])-np.arctan(M['ag'][0]))
    m = dNdO(M, c1, c2, analyzer)*dO
    return gaussian_filter(m, res_deg/da_deg, mode='constant') if res_deg > 0 else m
