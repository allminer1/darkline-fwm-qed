"""
beam_sim.py -- vacuum-emission-picture signal amplitudes for focused, pulsed laser beams
in the low-energy Heisenberg-Euler-type theory
    L = -F^2/4 + c1 (F.F)^2 + c2 (F.F~)^2  ==  (E^2-B^2)/2 + 4 c1 (E^2-B^2)^2 + 16 c2 (E.B)^2
(Heaviside-Lorentz, hbar=c=1, all quantities in eV units).  QED: c1 = alpha^2/(90 m^4), c2 = 7 alpha^2/(360 m^4).

Method (momentum space / angular spectrum):
  each beam j is a superposition of on-shell plane waves,
     calE_j(x,t) = Int d^3q/(2pi)^3  a_j(q) e_j(q) exp(i q.x - i Omega_j(q) t),  calB_j likewise with b_j(q),
  real field E = Re calE.  The positive-frequency part of the cubic vacuum polarization/magnetization that
  radiates at k4 = q1+q2-q3 is (6/8) * trilinear-symmetric form (calE1, calE2, conj calE3).  The signal amplitude
     S(k4,eps4) = sqrt(w4/2) (2pi)^-5 Int d^3q_a d^2q_s,perp  a1 a2 conj(a3) V / |df/dq_s,par|,
     V = (6/8)[eps4*.P_sym + (k4hat x eps4*).M_sym],
  with the energy constraint f = Om1+Om2-Om3-w4 = 0 solved exactly (Newton) for the longitudinal momentum
  of one beam (s), and   d^3N = d^3k4/(2pi)^3 |S|^2.
  The remaining 5-D integral is done by Gauss-Hermite cubature in the frame of the (analytically linearized)
  Laplace Gaussian of the integrand.  In the infinite-Rayleigh-length (IRL) / fixed-polarization model the
  integrand is exactly Gaussian, so the cubature is exact with one node (used as an internal check).

Beam models:  dispersion 'exact' (Om=|q|, full diffraction, exact Maxwell solution when pol='vector')
              or 'irl' (Om = khat.q: no diffraction, the IRL approximation of the literature);
              pol 'paraxial' (fixed e_j, b_j = khat_j x e_j) or 'vector' (e(q) = transverse projection of e_j,
              b(q) = qhat x e(q): every plane-wave component is a Maxwell solution -> beyond-paraxial).
"""
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
import itertools

# ---------------- constants / units (eV based) ----------------
ALPHA = 1 / 137.035999084
ME = 510998.95                      # eV
HBAR_EVS = 6.582119569e-16          # eV s
HBARC_EVM = 1.973269804e-7          # eV m
J_TO_EV = 1 / 1.602176634e-19
E_CRIT_VM = 1.32329e18              # V/m, m^2/e (Schwinger field)
E_HL_CRIT = ME**2 / np.sqrt(4 * np.pi * ALPHA)   # Schwinger field in HL eV^2

def fs(t):  return t * 1e-15 / HBAR_EVS          # fs -> eV^-1
def um(x):  return x * 1e-6 / HBARC_EVM          # micron -> eV^-1
def field_to_Vm(E):  return E / E_HL_CRIT * E_CRIT_VM

C1_QED = ALPHA**2 / (90 * ME**4)
C2_QED = 7 * ALPHA**2 / (360 * ME**4)


def unit(v):
    v = np.asarray(v, float); return v / np.linalg.norm(v)


def perp_basis(k):
    """two real unit vectors (u1,u2) with u1 x u2 = khat."""
    k = unit(k)
    a = np.array([1., 0, 0]) if abs(k[0]) < 0.9 else np.array([0, 1., 0])
    u1 = unit(a - (a @ k) * k); u2 = np.cross(k, u1)
    return u1, u2


def sph(theta, phi):
    """unit vector + e_theta, e_phi for polar angle theta from +z, azimuth phi from +x."""
    st, ct, sp, cp = np.sin(theta), np.cos(theta), np.sin(phi), np.cos(phi)
    n = np.stack([st * cp, st * sp, ct], -1)
    et = np.stack([ct * cp, ct * sp, -st], -1)
    ep = np.stack([-sp, cp, 0 * st], -1)
    return n, et, ep


class Beam:
    """Gaussian pulsed beam focused at x0 at time t0.
    w: 1/e field waist (scalar, or (w_u1, w_u2) along perp_basis(khat) / user basis 'ubasis')
    T: 1/e half-duration of the field envelope exp(-(t)^2/T^2) (Gaussian intensity FWHM = T*sqrt(2 ln2))
    pol: complex 3-vector (will be made transverse & normalized)
    E0 peak-field scale (the spectrum normalization); set via set_energy(W)."""

    def __init__(self, khat, omega, pol, w, T, x0=(0, 0, 0), t0=0.0, dispersion='exact',
                 polmodel='vector', E0=1.0, ubasis=None, chirp=0.0, name=''):
        self.k = unit(khat); self.w0 = float(omega)
        self.u1, self.u2 = perp_basis(self.k) if ubasis is None else (unit(ubasis[0]), np.cross(self.k, unit(ubasis[0])))
        w = np.atleast_1d(np.asarray(w, float))
        self.wa, self.wb = (w[0], w[0]) if w.size == 1 else (w[0], w[1])
        self.T = float(T)
        p = np.asarray(pol, complex); p = p - (p @ self.k) * self.k; self.pol = p / np.sqrt(np.vdot(p, p).real)
        self.x0 = np.asarray(x0, float); self.t0 = float(t0)
        self.disp = dispersion; self.polmodel = polmodel; self.E0 = E0; self.chirp = chirp; self.name = name
        # linearized quadratic form: |a| ~ exp(-1/4 d^T M d), d = q - k
        self.M = (self.wa**2 * np.outer(self.u1, self.u1) + self.wb**2 * np.outer(self.u2, self.u2)
                  + self.T**2 * np.outer(self.k, self.k))
        self.kvec = self.w0 * self.k

    # ---- dispersion
    def Omega(self, q):
        return np.linalg.norm(q, axis=-1) if self.disp == 'exact' else q @ self.k

    def gradOmega(self, q):
        return q / np.linalg.norm(q, axis=-1)[..., None] if self.disp == 'exact' else np.broadcast_to(self.k, q.shape)

    # ---- spectrum (complex), including focus offset/time and chirp
    def spectrum(self, q):
        Om = self.Omega(q)
        qa = q @ self.u1; qb = q @ self.u2
        logamp = -(qa**2 * self.wa**2 + qb**2 * self.wb**2) / 4 - (Om - self.w0)**2 * self.T**2 / 4
        phase = -(q @ self.x0) + Om * self.t0 + 0.5 * self.chirp * (Om - self.w0)**2
        pref = self.E0 * np.pi * self.wa * self.wb * np.sqrt(np.pi) * self.T   # -> calE(0,0) = E0 in paraxial IRL limit
        return pref * np.exp(logamp + 1j * phase)

    # ---- polarization of each plane-wave component
    def fields(self, q, pol=None):
        pol = self.pol if pol is None else np.asarray(pol, complex)
        if self.polmodel == 'paraxial':
            e = np.broadcast_to(pol, q.shape).astype(complex)
            b = np.broadcast_to(np.cross(self.k, pol), q.shape).astype(complex)
            return e, b
        qh = q / np.linalg.norm(q, axis=-1)[..., None]
        e = pol - (qh @ pol)[..., None] * qh          # transverse projection
        b = np.cross(qh, e)
        return e, b

    def _fields_unused(self, q):
        if self.polmodel == 'paraxial':
            e = np.broadcast_to(self.pol, q.shape).astype(complex)
            b = np.broadcast_to(np.cross(self.k, self.pol), q.shape).astype(complex)
            return e, b
        qh = q / np.linalg.norm(q, axis=-1)[..., None]
        e = self.pol - (qh @ self.pol)[..., None] * qh          # transverse projection
        b = np.cross(qh, e)
        return e, b

    # ---- energy normalization:  U = 1/2 Int d^3q/(2pi)^3 |a|^2 (|e|^2+|b|^2)/2
    def energy(self, n=24):
        x, wgt = hermegauss(n); wgt = wgt / np.sqrt(2 * np.pi)
        # |a|^2 ~ exp(-q_perp^2 w^2/2 - dOm^2 T^2/2): sigma_perp = 1/w, sigma_Om = 1/T
        sa, sb, sl = 1 / self.wa, 1 / self.wb, 1 / self.T
        X, Y, Z = np.meshgrid(x, x, x, indexing='ij'); W = (wgt[:, None, None] * wgt[None, :, None] * wgt[None, None, :])
        if self.disp == 'exact':
            qa, qb = X * sa, Y * sb
            Om = self.w0 + Z * sl
            qpar2 = Om**2 - qa**2 - qb**2
            ok = qpar2 > 0
            qpar = np.sqrt(np.where(ok, qpar2, 1.0))
            q = qa[..., None] * self.u1 + qb[..., None] * self.u2 + qpar[..., None] * self.k
            jac = Om / qpar                       # d^3q = d^2q_perp dOm (Om/q_par)
        else:
            q = (X * sa)[..., None] * self.u1 + (Y * sb)[..., None] * self.u2 + (self.w0 + Z * sl)[..., None] * self.k
            jac = np.ones_like(X); ok = np.ones_like(X, bool)
        a = self.spectrum(q); e, b = self.fields(q)
        g = 1.0 / ((2 * np.pi)**1.5 * sa * sb * sl)       # inverse Gaussian pdf normalization
        dens = np.abs(a)**2 * (np.sum(np.abs(e)**2, -1) + np.sum(np.abs(b)**2, -1)) / 2
        integrand = dens * jac * np.where(ok, 1, 0) / (np.exp(-(X**2 + Y**2 + Z**2) / 2) * g)
        return 0.5 * np.sum(W * integrand) / (2 * np.pi)**3

    def set_energy(self, W_eV):
        self.E0 = 1.0; U = self.energy(); self.E0 = np.sqrt(W_eV / U); return self.E0


# ---------------- four-photon vertex (trilinear symmetric P, M) ----------------
def vertex(c1, c2, F1, F2, F3, eps, k4h):
    """V = (6/8)[eps*.P_sym(1,2,3) + (k4h x eps*).M_sym(1,2,3)];  F_j = (E_j, B_j) complex arrays (...,3);
    beam-3 fields must already be complex-conjugated by the caller."""
    E1, B1 = F1; E2, B2 = F2; E3, B3 = F3
    ec = np.conj(eps); ep = np.cross(k4h, ec)
    dot = lambda a, b: np.sum(a * b, -1)
    d12 = dot(E1, E2) - dot(B1, B2); d23 = dot(E2, E3) - dot(B2, B3); d31 = dot(E3, E1) - dot(B3, B1)
    x12 = dot(E1, B2) + dot(E2, B1); x23 = dot(E2, B3) + dot(E3, B2); x31 = dot(E3, B1) + dot(E1, B3)
    pE = [dot(ec, E1), dot(ec, E2), dot(ec, E3)]; pB = [dot(ec, B1), dot(ec, B2), dot(ec, B3)]
    mE = [dot(ep, E1), dot(ep, E2), dot(ep, E3)]; mB = [dot(ep, B1), dot(ep, B2), dot(ep, B3)]
    P = (16 * c1 / 3) * (d12 * pE[2] + d23 * pE[0] + d31 * pE[1]) \
        + (16 * c2 / 3) * (x12 * pB[2] + x23 * pB[0] + x31 * pB[1])
    M = -(16 * c1 / 3) * (d12 * mB[2] + d23 * mB[0] + d31 * mB[1]) \
        + (16 * c2 / 3) * (x12 * mE[2] + x23 * mE[0] + x31 * mE[1])
    return 0.75 * (P + M)


def planewave_vertex(c1, c2, k1, e1, k2, e2, k3, e3, k4, e4):
    """stimulated plane-wave vertex for 1+2 -> 3+4 (beam 3 conjugated)."""
    F = lambda k, e: (np.asarray(e, complex), np.cross(unit(k), e).astype(complex))
    E3, B3 = F(k3, e3)
    return vertex(c1, c2, F(k1, e1), F(k2, e2), (np.conj(E3), np.conj(B3)), np.asarray(e4, complex), unit(k4))


# ---------------- signal amplitude for three beams ----------------
class Collision:
    """S(k4) for the term calE1 calE2 conj(calE3).  For two-beam signals pass the same Beam as b2 and b3."""

    def __init__(self, b1, b2, b3, c1=C1_QED, c2=C2_QED, solve=None):
        self.b = [b1, b2, b3]; self.c1 = c1; self.c2 = c2
        if solve is None:   # solve the energy constraint along the beam (1 or 2) least parallel to beam 3
            solve = 0 if (1 - b1.k @ b3.k) > (1 - b2.k @ b3.k) else 1
        self.s = solve; self.a = 1 - solve
        bs, ba, b3_ = self.b[self.s], self.b[self.a], b3
        self.ks = bs.k
        # linearized Gaussian:  z = (d_a(3), d_s(3)),  Q = 1/4 [d_a M_a d_a + d_s M_s d_s + (d_a+d_s+D) M3 (..)]
        Ma, Ms, M3 = ba.M, bs.M, b3_.M
        self.G = np.block([[Ma + M3, M3], [M3, Ms + M3]])
        # z = A u + bvec(k4); u = (d_a, d_s_perp1, d_s_perp2)
        self.sp1, self.sp2 = bs.u1, bs.u2
        den = 1 - bs.k @ b3_.k     # (k_s - k3).k_s  (valid for both dispersions at linear order)
        self.den = den
        ga = (ba.k - b3_.k); gs = (bs.k - b3_.k)
        A = np.zeros((6, 5))
        A[:3, :3] = np.eye(3)
        # d_s = p1 sp1 + p2 sp2 + par ks,  par = -(c + ga.d_a + gs.(p1 sp1 + p2 sp2))/den
        A[3:, 3] = self.sp1 - (gs @ self.sp1) / den * bs.k
        A[3:, 4] = self.sp2 - (gs @ self.sp2) / den * bs.k
        A[3:, :3] = -np.outer(bs.k, ga) / den
        self.A = A; self.ga = ga; self.gs = gs
        P = 0.5 * A.T @ self.G @ A          # precision of the 5-D Gaussian
        self.P = P; self.Sig = np.linalg.inv(P); self.L = np.linalg.cholesky(self.Sig)

    def _linear(self, k4):
        """mean of the Laplace Gaussian for each k4 (N,3) -> mu (N,5), plus offset vector b (N,6)."""
        b1, b2, b3 = self.b; ba, bs = self.b[self.a], self.b[self.s]
        w4 = np.linalg.norm(k4, axis=-1)
        D = b1.kvec + b2.kvec - b3.kvec - k4                       # (N,3)
        c0 = b1.w0 + b2.w0 - b3.w0 - w4 - D @ b3.k                    # constant part of f (linear)
        bvec = np.zeros((len(k4), 6)); bvec[:, 3:] = (-c0 / self.den)[:, None] * bs.k
        M3 = b3.M
        h = np.concatenate([D @ M3, D @ M3], -1)                     # (N,6)
        rhs = -(self.A.T @ (self.G @ bvec.T + h.T)).T * 0.5          # grad term
        mu = rhs @ self.Sig.T
        return mu, bvec, D, w4

    def _reconstruct(self, u, bvec, k4, newton=8):
        """u (N,n,5) -> q1,q2,q3 (N,n,3) with exact energy conservation; returns also |df/dq_s,par|."""
        ba, bs, b3 = self.b[self.a], self.b[self.s], self.b[2]
        z = u @ self.A.T + bvec[:, None, :]
        qa = ba.kvec + z[..., :3]
        qs = bs.kvec + z[..., 3:]
        w4 = np.linalg.norm(k4, axis=-1)[:, None]
        k4b = k4[:, None, :]
        for _ in range(newton):
            q3 = qa + qs - k4b
            f = ba.Omega(qa) + bs.Omega(qs) - b3.Omega(q3) - w4
            df = bs.gradOmega(qs) @ bs.k - np.sum(b3.gradOmega(q3) * bs.k, -1)
            qs = qs - (f / df)[..., None] * bs.k
        q3 = qa + qs - k4b
        df = bs.gradOmega(qs) @ bs.k - np.sum(b3.gradOmega(q3) * bs.k, -1)
        f = ba.Omega(qa) + bs.Omega(qs) - b3.Omega(q3) - w4
        q = [None, None]; q[self.a] = qa; q[self.s] = qs
        return q[0], q[1], q3, np.abs(df), np.abs(f)

    def amplitude(self, k4, eps4, n=5, scale=1.0, chunk=None, return_diag=False):
        """S(k4, eps4) (complex).  k4: (N,3) on-shell signal momenta [eV]; eps4: (N,3) or (N,P,3) polarizations."""
        k4 = np.atleast_2d(np.asarray(k4, float))
        eps4 = np.asarray(eps4, complex)
        if eps4.ndim == 2: eps4 = eps4[:, None, :]
        N = len(k4)
        x, w = hermegauss(n); w = w / w.sum()
        xi = np.array(list(itertools.product(x, repeat=5)))
        wn = np.prod(np.array(list(itertools.product(w, repeat=5))), -1)
        Lsc = self.L * scale
        logdet = np.log(np.linalg.det(Lsc))
        out = np.zeros((N, eps4.shape[1]), complex); maxf = 0.0
        if chunk is None: chunk = max(1, int(4e5 // len(xi)))
        b1, b2, b3 = self.b
        for i0 in range(0, N, chunk):
            sl = slice(i0, min(N, i0 + chunk))
            mu, bvec, D, w4 = self._linear(k4[sl])
            u = mu[:, None, :] + xi @ Lsc.T                         # (n_k, n_nodes, 5)
            q1, q2, q3, jac, fres = self._reconstruct(u, bvec, k4[sl])
            maxf = max(maxf, fres.max())
            amp = b1.spectrum(q1) * b2.spectrum(q2) * np.conj(b3.spectrum(q3)) / jac
            # importance ratio: 1/phi(u)  (phi = N(mu, Lsc Lsc^T))
            inv_phi = np.exp(0.5 * np.sum(xi**2, -1) + logdet + 2.5 * np.log(2 * np.pi))
            F1 = b1.fields(q1); F2 = b2.fields(q2); E3, B3 = b3.fields(q3); F3 = (np.conj(E3), np.conj(B3))
            k4h = (k4[sl] / w4[:, None])[:, None, :]
            for p in range(eps4.shape[1]):
                V = vertex(self.c1, self.c2, F1, F2, F3, eps4[sl, p][:, None, :], k4h)
                out[sl, p] = np.sum(wn * inv_phi * amp * V, -1)
        pref = np.sqrt(np.linalg.norm(k4, axis=-1) / 2) * (2 * np.pi)**-5
        S = out * pref[:, None]
        if return_diag: return S, maxf
        return S


def _qvec(beam, p, Om):
    """on-shell momentum from transverse part p (vector, ... ,3) and energy Om."""
    if beam.disp == 'exact':
        qpar2 = Om**2 - np.sum(p * p, -1)
        qpar = np.sqrt(np.maximum(qpar2, 1e-30 * Om**2))
        return p + qpar[..., None] * beam.k, Om / qpar, qpar2 > 0
    return p + Om[..., None] * beam.k, np.ones_like(Om), np.ones(Om.shape, bool)


def amplitude_nested(col, k4, eps4, n_out=9, n_in=8, scale=1.0, iters=3, pol_bases=None):
    """Nested cubature: outer 4-D Gauss-Hermite over the transverse momenta (p_a, p_s) of the two
    non-conjugated beams (marginal of the linearized Gaussian), inner 1-D Gauss-Hermite over Omega_a
    centred by a local (per outer node) Laplace fit of the exact log-integrand; Omega_s solved exactly.
    Exact on-shell kinematics; robust for tight focusing (curved energy shell)."""
    k4 = np.atleast_2d(np.asarray(k4, float)); eps4 = np.asarray(eps4, complex)
    if eps4.ndim == 2: eps4 = eps4[:, None, :]
    b1, b2, b3 = col.b; ba, bsb = col.b[col.a], col.b[col.s]
    N = len(k4)
    if pol_bases is None: pol_bases = ([b1.pol], [b2.pol], [b3.pol])
    nb = tuple(len(p) for p in pol_bases)
    out = np.zeros((N,) + nb + (eps4.shape[1],), complex)
    # marginal Gaussian of the transverse coords: u=(d_a(3), p_s(2)) -> (d_a.u1, d_a.u2, p_s1, p_s2)
    R = np.zeros((4, 5)); R[0, :3] = ba.u1; R[1, :3] = ba.u2; R[2, 3] = 1; R[3, 4] = 1
    Sig4 = R @ col.Sig @ R.T; L4 = np.linalg.cholesky(Sig4) * scale; logdet4 = np.log(np.linalg.det(L4))
    xo, wo = hermegauss(n_out); wo = wo / wo.sum()
    xi = np.array(list(itertools.product(xo, repeat=4))); wn = np.prod(np.array(list(itertools.product(wo, repeat=4))), -1)
    inv_phi = np.exp(0.5 * np.sum(xi**2, -1) + logdet4 + 2.0 * np.log(2 * np.pi))
    xin, win = hermegauss(n_in); win = win / win.sum()
    chunk = max(1, int(3e5 // (len(xi) * n_in)))
    for i0 in range(0, N, chunk):
        sl = slice(i0, min(N, i0 + chunk)); kk = k4[sl]; nk = len(kk)
        mu, bvec, D, w4 = col._linear(kk)
        m4 = mu @ R.T
        t = m4[:, None, :] + xi @ L4.T                                     # (nk, no, 4)
        pa = t[..., 0, None] * ba.u1 + t[..., 1, None] * ba.u2
        ps = t[..., 2, None] * bsb.u1 + t[..., 3, None] * bsb.u2
        w4b = w4[:, None]; k4b = kk[:, None, :]

        def solve_s(Oma):
            """given Omega_a (nk,no,...) solve Omega_s exactly; return everything."""
            qa, ja, oka = _qvec(ba, pa[..., None, :] if Oma.ndim == 3 else pa, Oma)
            P = pa[..., None, :] if Oma.ndim == 3 else pa
            Ps = ps[..., None, :] if Oma.ndim == 3 else ps
            K4 = k4b[..., None, :] if Oma.ndim == 3 else k4b
            W4 = w4b[..., None] if Oma.ndim == 3 else w4b
            Oms = bsb.w0 + 0 * Oma
            for _ in range(10):
                qs, js, oks = _qvec(bsb, Ps, Oms)
                q3 = qa + qs - K4
                f = Oma + Oms - b3.Omega(q3) - W4
                dqs = bsb.k * js[..., None] if bsb.disp == 'exact' else bsb.k   # dq_s/dOm_s = k * Om/qpar
                df = 1 - np.sum(b3.gradOmega(q3) * dqs, -1)
                Oms = Oms - f / df
            qs, js, oks = _qvec(bsb, Ps, Oms); q3 = qa + qs - K4
            dqs = bsb.k * js[..., None] if bsb.disp == 'exact' else bsb.k
            df = 1 - np.sum(b3.gradOmega(q3) * dqs, -1)
            ok = oka & oks & np.isfinite(Oms) & (Oms > 0)
            return qa, qs, q3, ja * js / np.abs(df), ok

        def logmag(Oma):
            qa, qs, q3, jac, ok = solve_s(Oma)
            q = [None, None]; q[col.a] = qa; q[col.s] = qs
            lm = (np.log(np.abs(b1.spectrum(q[0])) + 1e-300) + np.log(np.abs(b2.spectrum(q[1])) + 1e-300)
                  + np.log(np.abs(b3.spectrum(q3)) + 1e-300) + np.log(jac))
            return np.where(ok, lm, -1e30)

        # local Laplace in Omega_a: start at linear conditional mean ~ ba.w0 + mu_par
        c = ba.w0 + (mu[:, :3] @ ba.k)[:, None] + 0 * t[..., 0]
        h = np.full_like(c, 0.5 / ba.T)
        for _ in range(iters):
            lp, l0, lm_ = logmag(c + h), logmag(c), logmag(c - h)
            curv = (lp - 2 * l0 + lm_) / h**2; slope = (lp - lm_) / (2 * h)
            good = curv < 0
            step = np.where(good, -slope / np.where(good, curv, -1), 0.0)
            step = np.clip(step, -3 * h, 3 * h); c = c + step
            sig = np.where(good, 1 / np.sqrt(np.where(good, -curv, 1)), h)
            h = np.clip(sig, 0.05 / ba.T, 5 / ba.T)
        sig_in = h * 1.0
        Oma = c[..., None] + sig_in[..., None] * xin                         # (nk,no,nin)
        qa, qs, q3, jac, ok = solve_s(Oma)
        q = [None, None]; q[col.a] = qa; q[col.s] = qs
        amp = b1.spectrum(q[0]) * b2.spectrum(q[1]) * np.conj(b3.spectrum(q3)) * jac
        ok = ok & np.isfinite(amp)
        amp = np.where(ok, amp, 0)
        inv_phi_in = np.sqrt(2 * np.pi) * sig_in[..., None] * np.exp(0.5 * xin**2)
        k4h = (kk / w4[:, None])[:, None, None, :]
        F1s = [b1.fields(q[0], p) for p in pol_bases[0]]
        F2s = [b2.fields(q[1], p) for p in pol_bases[1]]
        F3s = [tuple(np.conj(x) for x in b3.fields(q3, p)) for p in pol_bases[2]]
        for i1, F1 in enumerate(F1s):
            for i2, F2 in enumerate(F2s):
                for i3, F3 in enumerate(F3s):
                    for p in range(eps4.shape[1]):
                        V = vertex(col.c1, col.c2, F1, F2, F3, eps4[sl, p][:, None, None, :], k4h)
                        contrib = amp * V
                        contrib = np.where(ok & np.isfinite(contrib), contrib, 0)
                        inner = np.sum(win * inv_phi_in * contrib, -1)                   # (nk,no)
                        out[sl, i1, i2, i3, p] = np.sum(wn * inv_phi * inner, -1)
    pref = np.sqrt(np.linalg.norm(k4, axis=-1) / 2) * (2 * np.pi)**-5
    out = out * pref.reshape((N,) + (1,) * (out.ndim - 1))
    if nb == (1, 1, 1): return out[:, 0, 0, 0, :]
    return out


def dN_dOmega(col, ndir, pols, w4_grid, n=5, scale=1.0, method='gh', **kw):
    """angular density d^2N/dOmega; method 'gh' (5-D Laplace-GH) or 'nested'."""
    from scipy.integrate import simpson
    Nd = len(ndir); res = np.zeros((len(w4_grid), Nd, pols.shape[1]))
    for i, w4 in enumerate(w4_grid):
        if method == 'nested':
            S = amplitude_nested(col, ndir * w4, pols, scale=scale, **kw)
        else:
            S = col.amplitude(ndir * w4, pols, n=n, scale=scale)
        res[i] = w4**2 / (2 * np.pi)**3 * np.abs(S)**2
    return simpson(res, x=w4_grid, axis=0)


def _dN_dOmega_old(col, ndir, pols, w4_grid, n=5, scale=1.0):
    """angular density d^2N/dOmega for directions ndir (N,3), polarizations pols (N,P,3);
    w4_grid: 1-D array of signal frequencies (Simpson-integrated).  Returns (N,P)."""
    from scipy.integrate import simpson
    Nd = len(ndir); res = np.zeros((len(w4_grid), Nd, pols.shape[1]))
    for i, w4 in enumerate(w4_grid):
        S = col.amplitude(ndir * w4, pols, n=n, scale=scale)
        res[i] = w4**2 / (2 * np.pi)**3 * np.abs(S)**2
    return simpson(res, x=w4_grid, axis=0)


# ======================================================================================
# Self-tests and benchmark (run:  python beam_sim.py)
# ======================================================================================
def _test_vertex(seed=1, ntrial=20):
    """V * w1 w2 w3 w4 == A_cov / 8 for random non-coplanar unequal-frequency on-shell kinematics, where
    A_cov = sum_pairings 8[c1 (f_i.f_j)(f_k.f_l) + c2 (f_i.f~_j)(f_k.f~_l)] (theory-track normalization)."""
    rng = np.random.default_rng(seed); g = np.diag([1, -1, -1, -1.])
    E = np.zeros((4, 4, 4, 4))
    for p in itertools.permutations(range(4)): E[p] = np.linalg.det(np.eye(4)[list(p)])
    low = lambda F: g @ F @ g
    dual = lambda F: 0.5 * np.einsum('mnrs,rs->mn', E, low(F))
    ff = lambda F, G: np.sum(F * low(G))
    c1, c2 = 0.37, 1.13; worst = 0
    for _ in range(ntrial):
        k1 = unit(rng.normal(size=3)) * rng.uniform(.5, 2); k2 = unit(rng.normal(size=3)) * rng.uniform(.5, 2)
        n3 = unit(rng.normal(size=3)); P = k1 + k2; En = np.linalg.norm(k1) + np.linalg.norm(k2)
        w3 = (En**2 - P @ P) / (2 * (En - P @ n3)); k3 = w3 * n3; k4 = P - k3
        pols = []
        for k in (k1, k2, k3, k4):
            u1, u2 = perp_basis(k); a = rng.uniform(0, np.pi); pols.append(np.cos(a) * u1 + np.sin(a) * u2)
        V = planewave_vertex(c1, c2, k1, pols[0], k2, pols[1], k3, pols[2], k4, pols[3])
        four = lambda k, s: np.concatenate([[s * np.linalg.norm(k)], s * k])
        fs_ = [np.outer(p, e) - np.outer(e, p) for p, e in zip([four(k1, 1), four(k2, 1), four(k3, -1), four(k4, -1)],
                                                            [np.concatenate([[0], e]) for e in pols])]
        A = sum(8 * (c1 * ff(fs_[i], fs_[j]) * ff(fs_[k], fs_[l]) + c2 * ff(fs_[i], dual(fs_[j])) * ff(fs_[k], dual(fs_[l])))
                for (i, j), (k, l) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))])
        w = np.prod([np.linalg.norm(k) for k in (k1, k2, k3, k4)])
        worst = max(worst, abs(V * w / A - 0.125) / 0.125)
    return worst


def gkk2022_benchmark(mu=5.5, thcol_deg=160., dth=0.1, dph=1.0):
    """Gies, Karbstein, Klar, PRD 106, 116005 (2022) [arXiv:2205.15684]: two 25 J, 25 fs (FWHM), 800 nm beams,
    pump w0 = lambda, probe w = mu*w0, collision angle thcol, probe pol x, pump beta2 = 90 deg, IRL model,
    interference term neglected; discernible photons N_sig(A_d) with background Eqs.(12),(17).
    Published (Table I): mu=5.5, 160 deg -> 5.839."""
    w0 = 1.55; lw = 2 * np.pi / w0; tau = 2 * np.sqrt(np.log(2)) * fs(25.0); T = tau / 2
    th = np.radians(thcol_deg); k2 = np.array([np.sin(th), 0, np.cos(th)])
    probe = Beam([0, 0, 1], w0, [1, 0, 0], mu * lw, T, dispersion='irl', polmodel='paraxial')
    pump = Beam(k2, w0, [0, 1, 0], lw, T, dispersion='irl', polmodel='paraxial')
    W = 25 * J_TO_EV; probe.set_energy(W); pump.set_energy(W)
    thv = np.concatenate([np.arange(dth / 2, 60, dth), np.arange(60.25, 180, 0.5)])
    dthv = np.concatenate([np.full(np.arange(dth / 2, 60, dth).size, dth), np.full(np.arange(60.25, 180, 0.5).size, 0.5)])
    phv = np.arange(dph / 2, 180, dph)
    TH, PH = np.meshgrid(np.radians(thv), np.radians(phv), indexing='ij')
    dOm = (2 * np.sin(TH) * np.radians(dthv)[:, None] * np.radians(dph)).ravel()
    tht, pht = TH.ravel(), PH.ravel()
    n, et, ep = sph(tht, pht); pols = np.stack([et, ep], 1)
    w4g = np.linspace(w0 - 0.3, w0 + 0.3, 31)
    rs = np.zeros(tht.size)
    for col in (Collision(probe, pump, pump), Collision(pump, probe, probe)):
        for i in range(0, tht.size, 20000):
            rs[i:i + 20000] += dN_dOmega(col, n[i:i + 20000], pols[i:i + 20000], w4g, n=1).sum(1)
    N0 = lw**2 * w0 * W / (2 * np.pi)
    t1 = np.arccos(np.clip(n[:, 2], -1, 1)); t2 = np.arccos(np.clip(n @ k2, -1, 1))
    rb = mu**2 * N0 * np.exp(-0.5 * w0**2 * lw**2 * mu**2 * t1**2) + N0 * np.exp(-0.5 * w0**2 * lw**2 * t2**2)
    m = rs >= rb
    return np.sum(rs * dOm * m), np.sum(rb * dOm * m)


if __name__ == '__main__':
    import time
    t0 = time.time()
    dv = _test_vertex(); print(f'vertex vs covariant amplitude: max rel. dev = {dv:.2e}'); assert dv < 1e-10
    b = Beam([0, 0, 1], 1.55, [1, 0, 0], 2 * np.pi / 1.55, 2 * np.sqrt(np.log(2)) * fs(25.) / 2, dispersion='irl', polmodel='paraxial')
    E0 = b.set_energy(25 * J_TO_EV)
    E0_gkk = np.sqrt(8 * np.sqrt(2 / np.pi) * 25 * J_TO_EV / (np.pi * (2 * np.pi / 1.55)**2 * 2 * np.sqrt(np.log(2)) * fs(25.)))
    print(f'energy normalization vs GKK Eq.(11): ratio = {E0 / E0_gkk:.12f}'); assert abs(E0 / E0_gkk - 1) < 1e-9
    Ns, Nb = gkk2022_benchmark()
    print(f'GKK2022 Table I (160 deg, mu=5.5): N_sig(A_d) = {Ns:.4f}  (published 5.839, residual {Ns / 5.839 - 1:+.4%});'
          f'  N_bg(A_d) = {Nb:.4f} (published 0.118)')
    assert abs(Ns / 5.839 - 1) < 0.02, 'benchmark failed'
    print(f'all checks passed in {time.time() - t0:.0f} s')
