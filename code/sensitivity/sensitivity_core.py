"""Physics core for the dark-line sensitivity study.

Units: natural Heaviside-Lorentz, hbar=c=1, energies in eV.
L = -F^2/4 + c1 (F.F)^2 + c2 (F.F~)^2  =>  L_int = 4 c1 (E^2-B^2)^2 + 16 c2 (E.B)^2
P = dL_int/dE = 16c1(E^2-B^2)E + 32c2(E.B)B ;  M = dL_int/dB = -16c1(E^2-B^2)B + 32c2(E.B)E
Signal photon number from the effective current J = dP/dt + curl M  (classical emission):
  dN/d^3k = omega |eps*.P~_+ + (k^ x eps*).M~_+|^2 / (16 pi^3)
(equivalent to OPAL Eq.(11) and Karbstein's e.P - e_{p+1}.M_K with M_K=-dL/dB).
Beams are exact superpositions of plane waves (vector angular spectrum, paraxial Gaussian
weights); each component carries its own k-vector and transverse polarization.
"""
import numpy as np
from itertools import permutations

alpha = 1/137.035999084
me = 510998.95                       # eV
hbar = 6.582119569e-16               # eV s
hbarc = 1.973269804e-5               # eV cm
J2eV = 1/1.602176634e-19
um = 1e-4/hbarc                      # 1 micron in eV^-1
fs = 1e-15/hbar                      # 1 fs in eV^-1
c1Q = alpha**2/(90*me**4)            # eV^-4
c2Q = 7*alpha**2/(360*me**4)

def I_to_eV4(I_Wcm2):
    return I_Wcm2*J2eV*hbar*hbarc**2

def E0_from_I(I_Wcm2):
    """HL field amplitude (eV^2) for cycle-averaged peak intensity I=E0^2/2."""
    return np.sqrt(2*I_to_eV4(I_Wcm2))

def I_from_beam(W_J, w0_um, tau_fs):
    """Peak intensity (W/cm^2) of Gaussian beam/pulse: W = I pi w0^2/2 * T sqrt(pi/2), T=tau/sqrt(2ln2)."""
    T = tau_fs*1e-15/np.sqrt(2*np.log(2))
    return W_J/(np.pi*(w0_um*1e-4)**2/2*T*np.sqrt(np.pi/2))

def dot(a, b):
    return np.sum(a*b, axis=-1)

def PM_plus(E, B, c1, c2):
    """Positive-frequency P_+, M_+ at omega1+omega2-omega3 for unit complex amplitudes
    a1 a2 a3*: (1/8) sum over the 6 slot permutations of the trilinear forms.
    E, B: lists [E1,E2,E3] of (...,3) arrays (slot 3 already conjugated)."""
    P = 0.; M = 0.
    for i, j, k in permutations(range(3)):
        s1 = dot(E[i], E[j]) - dot(B[i], B[j])
        s2 = dot(E[i], B[j])
        P = P + 16*c1*s1[..., None]*E[k] + 32*c2*s2[..., None]*B[k]
        M = M - 16*c1*s1[..., None]*B[k] + 32*c2*s2[..., None]*E[k]
    return P/8, M/8

def coef(n1, e1, n2, e2, n3, e3, n4, eps, c1, c2):
    """Plane-wave coupling C = eps.P_+ + (n4 x eps).M_+ for unit-amplitude beams."""
    E = [e1, e2, e3]
    B = [np.cross(n1, e1), np.cross(n2, e2), np.cross(n3, e3)]
    P, M = PM_plus(E, B, c1, c2)
    return dot(eps, P) + dot(np.cross(n4, eps), M)

def unit(v):
    return v/np.linalg.norm(v, axis=-1, keepdims=True)

def transverse(e, n):
    """Project polarization e onto the plane normal to n and normalize."""
    return unit(e - dot(e, n)[..., None]*n)

def basis_perp(n):
    """Two orthonormal vectors normal to n (n: (...,3))."""
    a = np.where(np.abs(n[..., 2:3]) < 0.9, np.array([0, 0, 1.]), np.array([1., 0, 0]))
    u = unit(np.cross(n, a)); v = np.cross(n, u)
    return u, v

# ---------------------------------------------------------------------------
# Beams: dict(n=unit axis, e=central polarization, omega=eV, w0=eV^-1, T=eV^-1 (field 1/e),
#             E0=eV^2, d=displacement eV^-1 (3,), dt=delay eV^-1)
def make_beam(n, e, omega, w0_um, tau_fs, E0, d_um=(0, 0, 0), dt_fs=0.0):
    n = unit(np.asarray(n, float)); e = transverse(np.asarray(e, float), n)
    return dict(n=n, e=e, omega=omega, w0=w0_um*um, T=tau_fs*fs/np.sqrt(2*np.log(2)),
                E0=E0, d=np.asarray(d_um, float)*um, dt=dt_fs*fs)

def sample_beam(b, N, rng):
    """Sample k-vectors from the normalized Gaussian angular/spectral density p(k)
    (field spectrum ~ exp(-k_perp^2 w0^2/4 - (k_par-omega)^2 T^2/4))."""
    u, v = basis_perp(b['n'])
    sp = np.sqrt(2)/b['w0']; sl = np.sqrt(2)/b['T']
    kp = rng.normal(0, sp, (N, 2)); kl = b['omega'] + rng.normal(0, sl, N)
    k = kl[:, None]*b['n'] + kp[:, :1]*u + kp[:, 1:]*v
    return k

def g_beam(b, k):
    """Un-normalized Gaussian spectral weight g(k) (ã = E0 pi^1.5 w0^2 T g)."""
    kpar = dot(k, b['n']); kperp2 = dot(k, k) - kpar**2
    return np.exp(-kperp2*b['w0']**2/4 - (kpar - b['omega'])**2*b['T']**2/4)

def phase_beam(b, k):
    """Phase factor of a displaced/delayed beam: E(x-d, t-dt) -> exp(-i k.d + i|k| dt)."""
    return np.exp(-1j*dot(k, b['d']) + 1j*np.linalg.norm(k, axis=-1)*b['dt'])

class FWM:
    """Monte-Carlo vector angular-spectrum evaluation of the stimulated FWM amplitude
    A(k) = 2 pi E10 E20 E30 pi^1.5 w3^2 T3 < g3(k3) C delta_eps(Delta) >_{k1~p1,k2~p2},
    k3 = k1 + k2 - k, Delta = |k| - |k1| - |k2| + |k3|;  dN/d^3k = omega |A|^2/(16 pi^3)."""
    def __init__(self, b1, b2, b3, c1=c1Q, c2=c2Q, Ns=20000, seed=1, eps_frac=0.12):
        self.b = [b1, b2, b3]; self.c1 = c1; self.c2 = c2
        rng = np.random.default_rng(seed)
        self.k1 = sample_beam(b1, Ns, rng); self.k2 = sample_beam(b2, Ns, rng)
        self.n1 = unit(self.k1); self.n2 = unit(self.k2)
        self.e1 = transverse(b1['e'], self.n1); self.e2 = transverse(b2['e'], self.n2)
        self.w1 = np.linalg.norm(self.k1, axis=-1); self.w2 = np.linalg.norm(self.k2, axis=-1)
        self.ph12 = phase_beam(b1, self.k1)*phase_beam(b2, self.k2)
        self.K = self.k1 + self.k2
        self.eps = eps_frac*min(np.sqrt(2)/bb['T'] for bb in self.b)
        self.pref = 2*np.pi*b1['E0']*b2['E0']*b3['E0']*np.pi**1.5*b3['w0']**2*b3['T']

    def amp(self, k, pol):
        """Complex amplitude for output 3-vector k (3,) and real polarization pol (3,)."""
        b3 = self.b[2]
        k3 = self.K - k; w3 = np.linalg.norm(k3, axis=-1); n3 = k3/w3[:, None]
        Delta = np.linalg.norm(k) - self.w1 - self.w2 + w3
        wd = np.exp(-0.5*(Delta/self.eps)**2)/(np.sqrt(2*np.pi)*self.eps)
        sel = wd > 1e-6*wd.max() if wd.max() > 0 else wd > 0
        if not np.any(sel):
            return 0j
        e3 = transverse(b3['e'], n3[sel])
        n4 = unit(k)[None, :]
        C = coef(self.n1[sel], self.e1[sel], self.n2[sel], self.e2[sel], n3[sel], e3,
                 np.broadcast_to(n4, (sel.sum(), 3)), np.broadcast_to(pol, (sel.sum(), 3)),
                 self.c1, self.c2)
        val = g_beam(b3, k3[sel])*np.conj(phase_beam(b3, k3[sel]))*self.ph12[sel]*C*wd[sel]
        return self.pref*val.sum()/len(self.w1)

def plane_amp(n1, e1, n2, e2, n3, e3, n4, eps, c1=c1Q, c2=c2Q):
    return coef(np.asarray(n1, float), np.asarray(e1, float), np.asarray(n2, float), np.asarray(e2, float),
                np.asarray(n3, float), np.asarray(e3, float), np.asarray(n4, float), np.asarray(eps, float), c1, c2)
