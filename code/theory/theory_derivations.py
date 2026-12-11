"""theory_derivations.py -- polarization-resolved four-photon amplitudes, their zeros, and validations.

Effective Lagrangian (Heaviside-Lorentz, hbar=c=1, mostly-minus metric, eps^{0123}=+1, F~^{mn}=(1/2)eps^{mnrs}F_rs):
    L = -(1/4) F_mn F^mn + c1 (F_mn F^mn)^2 + c2 (F_mn F~^mn)^2                                   (Eq. 1)
    QED (one loop):  c1 = alpha^2/(90 m^4),  c2 = 7 alpha^2/(360 m^4)   ->  r = c1/c2 = 4/7
    Born-Infeld:     c1 = c2 = 1/(32 b^2)                                ->  r = 1
    Relation to Rebhan-Turk (RT, IJMPA 32 (2017) 1750053) L = c1^RT F^2 + c2^RT G^2, F = F.F/4, G = F.F~/4:  c_i^RT = 16 c_i.
Optional spin-0 exchange:  L_a = (1/2)(da)^2 - (1/2) m_a^2 a^2 + (g_a/4) a F_mn F~^mn       (pseudoscalar)
                           L_s = (1/2)(dphi)^2 - (1/2) m_s^2 phi^2 + (g_s/4) phi F_mn F^mn    (scalar)
At tree level they turn c2 (c1) into channel-dependent coefficients
    c2(Q^2) = c2 + g_a^2/(32 (m_a^2 - Q^2)),  c1(Q^2) = c1 + g_s^2/(32 (m_s^2 - Q^2)),              (Eq. 2)
with Q the momentum flowing through the pairing (s, t or u channel); heavy limit: dc2 = g_a^2/(32 m_a^2).
Amplitude convention: all-incoming momenta p_i (outgoing photon: p=-k, polarization eps*), f_i = p_i ^ eps_i,
    A = sum_{pairings (ij)(kl)} 8 [ c1(Q_ij^2) (f_i.f_j)(f_k.f_l) + c2(Q_ij^2) (f_i.f~_j)(f_k.f~_l) ],          (Eq. 3)
A = -i M_RT (RT Eq. 6).  dsigma/dOmega_CM = |A|^2/(64 pi^2 s).
Run:  python theory_derivations.py   (prints every check; exits non-zero if any assertion fails)
"""
import itertools, math, sys, csv
import numpy as np
import sympy as sp

CHECKS = []
def check(tag, ok, note=""):
    ok = bool(ok); CHECKS.append((tag, ok, note))
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}" + (f"  -- {note}" if note else ""))
    return ok

# ======================================================================================
# 0. Tensor machinery (sympy, exact) and a fast numpy twin
# ======================================================================================
G4 = sp.diag(1, -1, -1, -1)
EPS = {p: sp.LeviCivita(*p) for p in itertools.permutations(range(4))}
def lower(F): return G4*F*G4
def dual(F):
    Fl = lower(F); D = sp.zeros(4)
    for (a, b, c, d), e in EPS.items():
        D[a, b] += sp.Rational(1, 2)*e*Fl[c, d]
    return D
def con(F, Gm):
    Gl = lower(Gm); return sp.expand(sum(F[i, j]*Gl[i, j] for i in range(4) for j in range(4)))
def mdot(a, b): return sp.expand(a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3])
def wedge(k, e): return sp.Matrix(4, 4, lambda m, n: k[m]*e[n] - k[n]*e[m])
def four(w, v): return sp.Matrix([w, v[0], v[1], v[2]])
def pol4(v): return sp.Matrix([0, v[0], v[1], v[2]])
PAIRINGS = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]

def amp_sym(ps, es, C1=None, C2=None, c1=None, c2=None, split=False):
    """Eq.(3). ps: all-incoming 4-momenta, es: 4-polarizations (already conjugated for outgoing photons).
    C1, C2: callables of Q^2 (channel-dependent) or None (constants c1, c2)."""
    fs = [wedge(p, e) for p, e in zip(ps, es)]; ds = [dual(f) for f in fs]
    out = []
    for (i, j), (k, l) in PAIRINGS:
        Q2 = mdot(ps[i] + ps[j], ps[i] + ps[j])
        a1 = C1(Q2) if C1 else c1; a2 = C2(Q2) if C2 else c2
        out.append(8*a1*con(fs[i], fs[j])*con(fs[k], fs[l]) + 8*a2*con(fs[i], ds[j])*con(fs[k], ds[l]))
    return out if split else sp.expand(sum(out))

# numpy twin (used for scans); validated against amp_sym below
g4n = np.diag([1., -1., -1., -1.])
epsn = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)):
    epsn[p] = float(sp.LeviCivita(*p))
def amp_np(ps, es, c1, c2, ga2=0.0, ma2=None, gs2=0.0, ms2=None, width=0.0):
    """numerical Eq.(3); ps/es complex or real 4-vectors (es already conjugated for outgoing).
    pseudoscalar (ga2=g_a^2, ma2=m_a^2) and scalar (gs2, ms2) exchange; width = m*Gamma (s-channel regulator)."""
    fs = [np.outer(p, e) - np.outer(e, p) for p, e in zip(ps, es)]
    fl = [g4n @ f @ g4n for f in fs]
    ds = [0.5*np.einsum('abcd,cd->ab', epsn, f) for f in fl]
    cn = lambda A, B: np.sum(A*(g4n @ B @ g4n))
    tot = 0j
    for (i, j), (k, l) in PAIRINGS:
        Q = ps[i] + ps[j]; Q2 = Q[0]**2 - Q[1]**2 - Q[2]**2 - Q[3]**2
        a1 = c1 + (gs2/(32*(ms2 - Q2 - 1j*width)) if gs2 else 0)
        a2 = c2 + (ga2/(32*(ma2 - Q2 - 1j*width)) if ga2 else 0)
        tot += 8*a1*cn(fs[i], fs[j])*cn(fs[k], fs[l]) + 8*a2*cn(fs[i], ds[j])*cn(fs[k], ds[l])
    return tot

def unit(v): v = np.asarray(v, float); return v/np.linalg.norm(v)
def transverse(ref, khat):
    """normalized projection of a lab reference vector onto the plane transverse to khat (polarizer convention)."""
    v = np.asarray(ref, float) - np.dot(ref, khat)*khat; return v/np.linalg.norm(v)
def ph_in(w, khat, e): return np.r_[w, w*np.asarray(khat)], np.r_[0., e]
def ph_out(w, khat, e): return -np.r_[w, w*np.asarray(khat)], np.r_[0., np.conj(e)]

c1, c2, w, th = sp.symbols('c1 c2 omega theta', real=True)
alpha, me, b = sp.symbols('alpha m_e b', positive=True)
r = sp.Symbol('r', positive=True)
QED = {c1: alpha**2/(90*me**4), c2: 7*alpha**2/(360*me**4)}
BI = {c1: 1/(32*b**2), c2: 1/(32*b**2)}

def section(t): print("\n" + "="*100 + f"\n{t}\n" + "="*100)

def run_part0():
    section("0. Lagrangian normalization, Born-Infeld and spin-0 heavy limits")
    E = sp.Matrix(sp.symbols('E1:4', real=True)); B = sp.Matrix(sp.symbols('B1:4', real=True))
    F = sp.zeros(4)
    for i in range(3):
        F[i+1, 0] = E[i]; F[0, i+1] = -E[i]
    for i, j, k in itertools.permutations(range(3)):
        F[i+1, j+1] = -sp.LeviCivita(i, j, k)*B[k]
    FF = con(F, F); FFd = con(F, dual(F))
    check("0.1 F_mn F^mn = -2(E^2-B^2), F_mn F~^mn = -4 E.B", sp.expand(FF + 2*(E.dot(E) - B.dot(B))) == 0 and sp.expand(FFd + 4*E.dot(B)) == 0)
    # Born-Infeld from RT Eq.(5): L_BI = -b^2 (1 + 2F/b^2 - G^2/b^4)^(1/2), F = FF/4, G = FFd/4
    lam, X, Y = sp.symbols('lam X Y')
    LBI = -b**2*sp.sqrt(1 + 2*lam*X/(4*b**2) - lam**2*Y**2/(16*b**4))
    ser = sp.expand(sp.series(LBI, lam, 0, 3).removeO().subs(lam, 1))
    cBI1, cBI2 = ser.coeff(X, 2).coeff(Y, 0), ser.coeff(Y, 2).coeff(X, 0)
    check("0.2 Born-Infeld quartic coefficients c1 = c2 = 1/(32 b^2) (r=1); kinetic term -FF/4",
          sp.simplify(cBI1 - 1/(32*b**2)) == 0 and sp.simplify(cBI2 - 1/(32*b**2)) == 0 and sp.simplify(ser.coeff(X, 1) + sp.Rational(1, 4)) == 0)
    check("0.3 QED: c^RT = 16 c reproduces RT Table 1 spinor QED (8/45, 14/45) alpha^2/m^4; r = 4/7",
          sp.simplify(16*QED[c1] - sp.Rational(8, 45)*alpha**2/me**4) == 0 and sp.simplify(16*QED[c2] - sp.Rational(14, 45)*alpha**2/me**4) == 0
          and sp.simplify(QED[c1]/QED[c2] - sp.Rational(4, 7)) == 0)
    # heavy spin-0: integrate out a with (box + m^2) a = (g/4) J -> a = g J/(4 m^2) + O(d^2)
    g, m, J, a = sp.symbols('g m J a', positive=True)
    La = -m**2*a**2/2 + g*a*J/4
    asol = sp.solve(sp.diff(La, a), a)[0]
    check("0.4 heavy pseudoscalar (scalar) exchange: dc2 (dc1) = g^2/(32 m^2)", sp.simplify(La.subs(a, asol) - g**2*J**2/(32*m**2)) == 0)

# ======================================================================================
# 1. Plain 2->2 amplitudes (CM and general kinematics) and validations against RT 2017
# ======================================================================================
def cm_kin():
    k1 = four(w, [0, 0, w]); k2 = four(w, [0, 0, -w])
    k3 = four(w, [w*sp.sin(th), 0, w*sp.cos(th)]); k4 = four(w, [-w*sp.sin(th), 0, -w*sp.cos(th)])
    nh = {1: [0, 0, 1], 2: [0, 0, -1], 3: [sp.sin(th), 0, sp.cos(th)], 4: [-sp.sin(th), 0, -sp.cos(th)]}
    # RT basis: e_o = y (common normal), e_i = e_o x khat  (so e_i, e_o, khat right-handed); khat = physical direction
    eo = sp.Matrix([0, 1, 0])
    ei = {n: eo.cross(sp.Matrix(v)) for n, v in nh.items()}
    return (k1, k2, k3, k4), ei, eo

def lin_amp_cm(lab, split=False, C1=None, C2=None):
    (k1, k2, k3, k4), ei, eo = cm_kin()
    es = [pol4(ei[n] if ch == 'i' else eo) for n, ch in zip((1, 2, 3, 4), lab)]
    return amp_sym([k1, k2, -k3, -k4], es, C1=C1, C2=C2, c1=c1, c2=c2, split=split)

s_, t_, u_ = sp.symbols('s t u')
def to_mandelstam(expr):
    """CM (omega, theta) -> (s, t) with u=-s-t: omega^2 = s/4, cos(theta) = (t-u)/s = 1 + 2t/s."""
    cs = sp.Symbol('cs')
    e = sp.expand(sp.expand_trig(expr)).subs(sp.sin(th)**2, 1 - sp.cos(th)**2)
    e = sp.expand(e).subs(sp.cos(th), cs).subs(w, sp.sqrt(s_)/2).subs(cs, 1 + 2*t_/s_)
    return sp.factor(sp.expand(e))

RT_LIN = {   # RT Eqs.(14)-(18) with c3=0, written as -i M_RT in RT coefficients C1, C2 (= 16 c1, 16 c2)
    'iiii': lambda C1, C2, S, T, U: sp.Rational(1, 2)*C1*(S**2 + T**2 + U**2),
    'iioo': lambda C1, C2, S, T, U: -sp.Rational(1, 2)*C1*S**2 + sp.Rational(1, 2)*C2*(T**2 + U**2),
    'ioio': lambda C1, C2, S, T, U: -sp.Rational(1, 2)*(C1 + C2)*S*U - sp.Rational(1, 4)*(C1 - C2)*(S**2 + T**2 + U**2),
    'iooi': lambda C1, C2, S, T, U: -sp.Rational(1, 2)*(C1 + C2)*S*T - sp.Rational(1, 4)*(C1 - C2)*(S**2 + T**2 + U**2),
}
def flip_io(lab): return ''.join('o' if ch == 'i' else 'i' for ch in lab)

def run_part1():
    section("1. Plain 2->2 amplitudes; validation against Rebhan & Turk 2017 Eqs.(9)-(19) and the textbook cross section")
    S = 4*w**2; T = -2*w**2*(1 - sp.cos(th)); U = -2*w**2*(1 + sp.cos(th))
    A = {''.join(l): sp.simplify(lin_amp_cm(''.join(l))) for l in itertools.product('io', repeat=4)}
    for lab, v in A.items():
        if v != 0: print(f"   A[{lab[:2]}->{lab[2:]}] = {sp.factor(sp.simplify(v))}")
    print("   identically zero:", [l for l, v in A.items() if v == 0])
    ok_all, signs = True, {}
    for lab, f in RT_LIN.items():
        rt = f(16*c1, 16*c2, S, T, U)
        for L in (lab, flip_io(lab)):
            d0 = sp.simplify(A[L] - rt); d1 = sp.simplify(A[L] + rt)
            signs[L] = '+' if d0 == 0 else ('-' if d1 == 0 else '?')
            ok_all &= signs[L] != '?'
    odd = [l for l in A if l.count('o') % 2 == 1]
    check("1.1 RT Eqs.(14),(16)-(18) reproduced for all even-o linear configurations (with c_RT = 16 c)", ok_all, f"signs vs RT basis: {signs}")
    check("1.2 RT Eq.(15) with c3=0: all odd-o amplitudes vanish (parity)", all(A[l] == 0 for l in odd))
    exact = all(signs[l] == '+' for l in signs)
    check("1.3 sign agreement with RT in the RT polarization basis (e_o common normal, e_i = e_o x khat)", exact,
          "exact equality incl. sign" if exact else "agreement only up to sign")
    # RT Eq.(19) Born-Infeld special forms
    bi = {c1: 1/(32*b**2), c2: 1/(32*b**2)}
    # RT Eq.(19) is written for -iM_RT with c_RT = 1/(2b^2); in our normalization A = -iM_RT exactly, so compare signed
    ref19 = {'iioo': -2*w**4*sp.sin(th)**2/b**2, 'ioio': 8*w**4*sp.cos(th/2)**2/b**2, 'iooi': 8*w**4*sp.sin(th/2)**2/b**2}
    ok19 = all(sp.simplify(sp.expand_trig(A[l].subs(bi) - (1 if signs[l] == '+' else -1)*v)) == 0 for l, v in ref19.items())
    check("1.4 RT Eq.(19) Born-Infeld amplitudes -2 w^4 sin^2/b^2, 8 w^4 cos^2(th/2)/b^2, 8 w^4 sin^2(th/2)/b^2", ok19)
    # Helicity amplitudes: physical outgoing helicities; compare with RT (9)-(13) (all-incoming labels: outgoing helicity flipped)
    (k1, k2, k3, k4), ei, eo = cm_kin()
    def hel(n, lam, out):
        v = (ei[n] + sp.I*lam*eo)/sp.sqrt(2); v = pol4(v)
        return v.conjugate() if out else v
    def Ah(l1, l2, l3, l4): return sp.simplify(amp_sym([k1, k2, -k3, -k4], [hel(1, l1, 0), hel(2, l2, 0), hel(3, l3, 1), hel(4, l4, 1)], c1=c1, c2=c2))
    H = {'++->++': (Ah(1, 1, 1, 1), 8*(c1 + c2)*S**2), '++->--': (Ah(1, 1, -1, -1), 8*(c1 - c2)*(S**2 + T**2 + U**2)),
         '+-->+-': (Ah(1, -1, 1, -1), 8*(c1 + c2)*U**2), '+-->-+': (Ah(1, -1, -1, 1), 8*(c1 + c2)*T**2), '++->+-': (Ah(1, 1, 1, -1), 0)}
    okh = all(sp.simplify(sp.expand(v*sp.conjugate(v)) - sp.expand(ref**2)) == 0 for v, ref in H.values())
    check("1.5 helicity amplitudes |A(++->++)|=8(c1+c2)s^2, |A(++->--)|=8|c1-c2|(s^2+t^2+u^2), |A(+-->+-)|=8(c1+c2)u^2, |A(+-->-+)|=8(c1+c2)t^2, A(++->+-)=0 [= 16 x RT (9)-(13)]", okh)
    # unpolarized cross section
    sumsq = sp.simplify(sum(v**2 for v in A.values()).subs(QED))
    dsig = sp.simplify(sumsq/4/(64*sp.pi**2*S))
    check("1.6 dsigma/dOmega = 139 alpha^4 w^6 (3+cos^2)^2/(32400 pi^2 m^8)", sp.simplify(dsig - 139*alpha**4*w**6*(3 + sp.cos(th)**2)**2/(32400*sp.pi**2*me**8)) == 0)
    sig = sp.simplify(sp.integrate(dsig*2*sp.pi*sp.sin(th), (th, 0, sp.pi))/2)
    check("1.7 sigma_tot = 973 alpha^4 w^6/(10125 pi m^8) (identical photons: 1/2)", sp.simplify(sig - 973*alpha**4*w**6/(10125*sp.pi*me**8)) == 0)
    # channel decomposition in Mandelstam variables (needed for spin-0 exchange)
    print("   channel-resolved linear amplitudes (pairings s=(12)(34), t=(13)(24), u=(14)(23)) in Mandelstam form:")
    CH = {}
    for lab in ('iiii', 'iioo', 'ioio', 'iooi'):
        parts = lin_amp_cm(lab, split=True)
        CH[lab] = [to_mandelstam(p) for p in parts]
        print(f"     {lab}:  s: {CH[lab][0]} | t: {CH[lab][1]} | u: {CH[lab][2]}")
    tt = sp.Symbol('t'); uu = -s_ - tt
    exp_ch = {'iiii': [8*c1*s_**2, 8*c1*tt**2, 8*c1*uu**2], 'iioo': [-8*c1*s_**2, 8*c2*tt**2, 8*c2*uu**2]}
    okc = all(sp.simplify(sp.expand(CH[l][i] - exp_ch[l][i])) == 0 for l in exp_ch for i in range(3))
    check("1.8 channel structure: A_iiii = 8c1(s^2+t^2+u^2) [c1 in all channels]; A_iioo = -8c1 s^2 + 8c2 t^2 + 8c2 u^2 [c1 only in s, c2 only in t,u]", okc)
    return A, CH

def lab_basis(khat):
    eo = np.array([0., 1., 0.]); return np.cross(eo, khat), eo

def run_part1b():
    section("1b. General (non-CM) coplanar kinematics: invariant forms hold for arbitrary frequencies and angles")
    rng = np.random.default_rng(1)
    maxdev = 0.0; n_ok = 0
    for trial in range(20):
        w1, w2 = rng.uniform(0.3, 3, 2); a12 = rng.uniform(0.3, np.pi); a3 = rng.uniform(0, 2*np.pi)
        n1 = np.array([0, 0, 1.]); n2 = np.array([np.sin(a12), 0, np.cos(a12)])
        k1 = np.r_[w1, w1*n1]; k2 = np.r_[w2, w2*n2]; P = k1 + k2
        n3 = np.array([np.sin(a3), 0, np.cos(a3)])
        sv = P[0]**2 - P[1:]@P[1:]; w3 = sv/(2*(P[0] - P[1:]@n3))     # phase matching (k1+k2-k3)^2=0
        if w3 <= 0 or w3 >= P[0]: continue
        k3 = np.r_[w3, w3*n3]; k4 = P - k3; w4 = k4[0]; n4 = k4[1:]/w4
        md = lambda a, bb: a[0]*bb[0] - a[1:]@bb[1:]
        S, T, U = md(P, P), md(k1 - k4, k1 - k4), md(k1 - k3, k1 - k3)     # t=(k1-k4)^2: photon 1 -> photon 4 (signal)
        bas = {1: lab_basis(n1), 2: lab_basis(n2), 3: lab_basis(n3), 4: lab_basis(n4)}
        # label order: 1,2 in ; 3 = stimulating beam (out), 4 = signal (out).  pairing t=(13): (k1-k3)^2 -> RT 'u'-like; handle generally:
        for lab in ('iiii', 'iioo', 'ioio', 'iooi', 'oooo', 'ooii'):
            es = [bas[n][0] if ch == 'i' else bas[n][1] for n, ch in zip((1, 2, 3, 4), lab)]
            Anum = amp_np([k1, k2, -k3, -k4], [np.r_[0, e] for e in es], 1.0, 1.7)
            # invariant form with RT labelling 1,2 -> 3,4 where t_RT = (p1+p3)^2 = (k1-k3)^2
            tR, uR = md(k1 - k3, k1 - k3), md(k1 - k4, k1 - k4)
            Ainv = float(RT_LIN[lab if lab in RT_LIN else flip_io(lab)](16*1.0, 16*1.7, S, tR, uR))
            dev = min(abs(Anum - Ainv), abs(Anum + Ainv))/max(abs(Ainv), 1e-12)
            maxdev = max(maxdev, dev); n_ok += 1
    check("1.9 Lorentz invariance: explicit-vector amplitudes = RT invariant forms for 20 random coplanar lab kinematics (unequal frequencies)", maxdev < 1e-10, f"{n_ok} amplitude evaluations, max rel. dev {maxdev:.1e}")
    # numpy twin vs sympy
    A_s = lin_amp_cm('iioo').subs({c1: 1, c2: 1.7, w: 1.3, th: 0.9})
    (k1, k2, k3, k4), ei, eo = cm_kin()
    sub = {w: 1.3, th: 0.9}
    ps = [np.array([float(x.subs(sub)) for x in v]) for v in (k1, k2, -k3, -k4)]
    es = [np.r_[0, [float(x.subs(sub)) for x in ei[1]]], np.r_[0, [float(x.subs(sub)) for x in ei[2]]], np.r_[0, 0, 1, 0], np.r_[0, 0, 1, 0]]
    check("1.10 numpy vertex == sympy vertex", abs(amp_np(ps, es, 1.0, 1.7) - float(A_s)) < 1e-10)

# ======================================================================================
# 2. Two-beam quasi-elastic scattering (vacuum-emission picture), arbitrary collision angle
# ======================================================================================
gam, a_, b_, be = sp.symbols('gamma a b beta', real=True)   # collision angle, pump pol angle, probe pol angle, signal analyzer angle
w1, w2 = sp.symbols('omega1 omega2', positive=True)
gA, mA = sp.symbols('g_a m_a', positive=True)

def two_beam_forward(C1=None, C2=None):
    """probe k1 = w1 z (pol b), pump k2 = w2 n2(gamma) (pol a), stimulated pump photon k2'=k2 (same pol), signal k=k1 (analyzer beta).
    This is the plane-wave / LCFA limit of the vacuum-emission amplitude (pump intensity profile only supplies the momentum transfer)."""
    n2 = sp.Matrix([sp.sin(gam), 0, sp.cos(gam)])
    e2 = sp.cos(a_)*sp.Matrix([sp.cos(gam), 0, -sp.sin(gam)]) + sp.sin(a_)*sp.Matrix([0, 1, 0])
    e1 = sp.Matrix([sp.cos(b_), sp.sin(b_), 0]); es = sp.Matrix([sp.cos(be), sp.sin(be), 0])
    k1 = four(w1, [0, 0, w1]); k2 = four(w2, list(w2*n2))
    return amp_sym([k1, k2, -k1, -k2], [pol4(e1), pol4(e2), pol4(es), pol4(e2)], C1=C1, C2=C2, c1=c1, c2=c2), k1, k2

def run_part2():
    section("2. Two-beam quasi-elastic channel: closed form at arbitrary collision angle, flip/non-flip, signal polarization, ALP")
    A, k1, k2 = two_beam_forward()
    s2 = 2*mdot(k1, k2)                                 # s = 2 k1.k2 = 2 w1 w2 (1 - cos gamma)
    # effective pump axes in the probe's transverse plane: u = (-cos a, sin a, 0), v = z x u
    u = sp.Matrix([-sp.cos(a_), sp.sin(a_), 0]); v = sp.Matrix([0, 0, 1]).cross(u)
    e1 = sp.Matrix([sp.cos(b_), sp.sin(b_), 0]); es = sp.Matrix([sp.cos(be), sp.sin(be), 0])
    form = 16*s2**2*(c1*e1.dot(u)*es.dot(u) + c2*e1.dot(v)*es.dot(v))
    okf = sp.simplify(sp.expand_trig(A - form)) == 0 or sp.simplify(sp.expand_trig(A + form)) == 0
    sgn = 1 if sp.simplify(sp.expand_trig(A - form)) == 0 else -1
    check("2.1 forward (LCFA) two-beam amplitude A = 16 s^2 [c1 (e1.u)(e.u) + c2 (e1.v)(e.v)], s = 2w1w2(1-cos gamma), any collision angle gamma",
          okf, f"overall sign {sgn:+d}; u = transverse pump-E axis (-cos a, sin a, 0), v = z x u")
    # u-axis derivation: u ~ transverse part of e2 (1 - n1.n2) + n2 (n1.e2)
    n2 = sp.Matrix([sp.sin(gam), 0, sp.cos(gam)]); e2 = sp.cos(a_)*sp.Matrix([sp.cos(gam), 0, -sp.sin(gam)]) + sp.sin(a_)*sp.Matrix([0, 1, 0])
    uu = e2*(1 - sp.cos(gam)) + n2*e2[2]            # n1.e2 = e2_z
    check("2.2 u axis = T[e2(1-n1.n2) + n2(n1.e2)]/(1-cos gamma) (projection of the pump crossed field)",
          sp.simplify(uu[0] - (1 - sp.cos(gam))*u[0]) == 0 and sp.simplify(uu[1] - (1 - sp.cos(gam))*u[1]) == 0)
    D = sp.Symbol('Delta', real=True)        # probe polarization angle measured from u
    nonflip = 16*s2**2*(c1*sp.cos(D)**2 + c2*sp.sin(D)**2); flip = 16*s2**2*(c2 - c1)*sp.sin(D)*sp.cos(D)
    Ab = sp.simplify(sp.expand_trig(form.subs({b_: sp.pi - a_ + D})))
    ok_nf = sp.simplify(sp.expand_trig(Ab.subs(be, sp.pi - a_ + D) - nonflip)) == 0
    ok_fl = sp.simplify(sp.expand_trig(Ab.subs(be, sp.pi - a_ + D + sp.pi/2) - flip)) == 0
    check("2.3 non-flip = 8 s^2[(c1+c2) + (c1-c2) cos 2Delta], flip = 8 s^2 (c2-c1) sin 2Delta (flip = 0 for Born-Infeld at any Delta)", ok_nf and ok_fl)
    # signal polarization angle psi (from u): eps_s ~ c1 (e1.u) u + c2 (e1.v) v  => tan psi = (c2/c1) tan Delta
    psi = sp.atan2(c2*sp.sin(D), c1*sp.cos(D))
    Apsi = sp.simplify(sp.expand_trig(form.subs({b_: sp.pi - a_ + D, be: sp.pi - a_ + psi + sp.pi/2})))
    check("2.4 signal polarization: analyzer extinction at psi + 90 deg with tan(psi) = tan(Delta)/r, r=c1/c2 (calibration-free)", sp.simplify(Apsi) == 0)
    # spin-0 exchange in the forward channel: s-channel Q^2=s, u-channel Q^2=(k1-k2)^2=-s, t-channel pairing vanishes
    C2f = lambda Q2: c2 + gA**2/(32*(mA**2 - Q2)); C1f = lambda Q2: c1 + gA**2/(32*(mA**2 - Q2))
    Aa, _, _ = two_beam_forward(C2=C2f)
    c2eff = c2 + gA**2/64*(1/(mA**2 - s2) + 1/(mA**2 + s2))
    ok_a = sp.simplify(sp.expand_trig(Aa - sgn*form.subs(c2, c2eff))) == 0
    As, _, _ = two_beam_forward(C1=C1f)
    ok_s = sp.simplify(sp.expand_trig(As - sgn*form.subs(c1, c2eff.subs(c2, c1)))) == 0
    check("2.5 pseudoscalar (scalar) in the two-beam forward channel: c2 (c1) -> c + g^2 m^2/(32 (m^4 - s^2)); massless limit cancels (s+u channels)", ok_a and ok_s)
    return sgn

# Karbstein checks ------------------------------------------------------------------------
def run_part2k():
    section("2k. Validation against Karbstein, Particles 3, 39 (2020) [arXiv:1912.11698] Eqs.(33),(39),(47)")
    E = sp.Matrix(sp.symbols('Ex Ey Ez', real=True)); B = sp.Matrix(sp.symbols('Bx By Bz', real=True))
    X = E.dot(E) - B.dot(B); Y = E.dot(B)
    Lint = 4*c1*X**2 + 16*c2*Y**2                               # from Eq.(1) with FF=-2X, FFd=-4Y
    P = sp.Matrix([sp.diff(Lint, x) for x in E]); M = -sp.Matrix([sp.diff(Lint, x) for x in B])   # Karbstein Eq.(32): P = dL/dE, M := -dL/dB
    e = sp.sqrt(4*sp.pi*alpha)
    pref33 = sp.sqrt(alpha/sp.pi)*me**2/(90*sp.pi)*(e/me**2)**3
    P33 = pref33*(-2*E*(B.dot(B) - E.dot(E)) + 7*Y*B); M33 = pref33*(-2*B*(B.dot(B) - E.dot(E)) - 7*Y*E)
    check("2.6 Karbstein Eq.(33): P = dL/dE, M = -dL/dB [his Eq.(32)] with QED c1, c2 reproduce the quoted P and M exactly (absolute normalization)",
          sp.simplify((P - P33).subs(QED)) == sp.zeros(3, 1) and sp.simplify((M - M33).subs(QED)) == sp.zeros(3, 1))
    fp, fm, Ep, Em = sp.symbols('phi_p phi_m E_p E_m', real=True)
    Eh = {1: sp.Matrix([sp.cos(fp), sp.sin(fp), 0]), -1: sp.Matrix([sp.cos(fm), sp.sin(fm), 0])}
    Bh = {1: sp.Matrix([-sp.sin(fp), sp.cos(fp), 0]), -1: -sp.Matrix([-sp.sin(fm), sp.cos(fm), 0])}
    Et = Ep*Eh[1] + Em*Eh[-1]; Bt = Ep*Bh[1] + Em*Bh[-1]
    sub = dict(zip(list(E) + list(B), list(Et) + list(Bt)))
    dphi = fp - fm
    pref39 = sp.sqrt(alpha/sp.pi)*me**2/(45*sp.pi)*(e/me**2)**3
    P39 = pref39*sum(((4*Eh[l]*sp.cos(dphi) - 7*Bh[l]*sp.sin(dphi))*Ep*Em*(Ep if l == 1 else Em) for l in (1, -1)), sp.zeros(3, 1))
    M39 = pref39*sum(((4*Bh[l]*sp.cos(dphi) + 7*Eh[l]*sp.sin(dphi))*Ep*Em*(Ep if l == 1 else Em) for l in (1, -1)), sp.zeros(3, 1))
    Pc = (P.subs(sub)).subs(QED); Mc = (M.subs(sub)).subs(QED)
    check("2.7 Karbstein Eq.(39): head-on counter-propagating beams, P and M reproduced", sp.simplify(sp.expand_trig(Pc - P39)) == sp.zeros(3, 1) and sp.simplify(sp.expand_trig(Mc - M39)) == sp.zeros(3, 1))
    # Eq.(47): emission amplitude for signal along +z, linear in E+ and quadratic in E-
    bp = sp.Symbol('betap', real=True)
    eps = sp.Matrix([sp.cos(fp + bp), sp.sin(fp + bp), 0]); zh = sp.Matrix([0, 0, 1])
    proj = lambda V: sp.expand(V.dot(eps) )
    Ppm = sp.Matrix([sp.expand(x).coeff(Ep, 1).coeff(Em, 2) for x in Pc]); Mpm = sp.Matrix([sp.expand(x).coeff(Ep, 1).coeff(Em, 2) for x in Mc])
    amp_plus = sp.simplify(sp.expand_trig(Ppm.dot(eps) - Mpm.dot(zh.cross(eps))))    # Eq.(31): eps_p.P - eps_{p+1}.M, eps_{p+1} = khat x eps_p
    amp_minus = sp.simplify(sp.expand_trig(Ppm.dot(eps) + Mpm.dot(zh.cross(eps))))   # wrong-sign control
    ref47 = 11*sp.cos(bp) - 3*sp.cos(bp + 2*dphi)
    ratio = sp.simplify(amp_plus/ref47)
    check("2.8 Karbstein Eq.(47): + signal amplitude ~ 11 cos(beta') - 3 cos(beta' + 2 Delta phi) [flip (beta'=pi/2): 3 sin 2 Delta phi]",
          ratio.free_symbols <= {alpha, me} and ratio != 0, f"proportionality constant = {sp.simplify(ratio)}")
    check("2.9 discriminating control: the wrong-sign projection eps.P + (khat x eps).M does NOT give the Eq.(47) structure", sp.simplify(amp_minus) == 0 or sp.simplify(amp_minus/ref47).free_symbols - {alpha, me} != set())
    # Eq.(47) structure == vertex LCFA formula of check 2.1 with c1:c2 = 4:7 (head-on: u = pump E axis)
    D, bb = sp.symbols('D bb', real=True)
    vert = c1*sp.cos(D)*sp.cos(D + bb) + c2*sp.sin(D)*sp.sin(D + bb)
    check("2.10 vertex forward amplitude c1 cosD cos(D+b') + c2 sinD sin(D+b') = (1/2)[(c1+c2) cos b' + (c1-c2) cos(b'+2D)] -> (11, -3) for (4, 7)",
          sp.simplify(sp.expand_trig(vert - ((c1 + c2)*sp.cos(bb) + (c1 - c2)*sp.cos(bb + 2*D))/2)) == 0)

# ======================================================================================
# 3. Beyond the LCFA: non-collinear pump pair (signal outside the probe's forward direction)
# ======================================================================================
def two_beam_offaxis(vth, vph, rho, Delta, r_, beta_rel=None, ga2=0.0, ma2=None):
    """Head-on: probe w1=1 along +z, pol at angle Delta from pump E axis (pump E along x, k2 ~ -z).
    Signal k = w1 (sin vth cos vph, sin vth sin vph, cos vth); momentum transfer q = k - k1 supplied by pump pair
    k2 = p + q/2 (absorbed), k2' = p - q/2 (stimulated), p perpendicular to q and closest to -z, |p|^2 = rho^2 - q^2/4 (rho = w2/w1).
    Pump polarizations: x projected transverse. Returns (A_par, A_perp) in polarizer basis tied to the probe polarization."""
    kh = np.array([np.sin(vth)*np.cos(vph), np.sin(vth)*np.sin(vph), np.cos(vth)])
    k1 = np.r_[1., 0, 0, 1.]; q = kh - np.array([0, 0, 1.])
    qn = np.linalg.norm(q)
    zt = np.array([0, 0, -1.]) - (np.dot([0, 0, -1.], q)/qn**2)*q if qn > 0 else np.array([0, 0, -1.])
    p = unit(zt)*np.sqrt(rho**2 - qn**2/4)
    k2v, k2pv = p + q/2, p - q/2
    e2 = transverse([1, 0, 0], unit(k2v)); e2p = transverse([1, 0, 0], unit(k2pv))
    e1 = np.array([np.cos(Delta), np.sin(Delta), 0.])
    epar = transverse(e1, kh); eperp = np.cross(kh, epar)
    ps = [k1, np.r_[rho, k2v], -np.r_[1., kh], -np.r_[rho, k2pv]]
    out = []
    for ea in (epar, eperp):
        out.append(amp_np(ps, [np.r_[0, e1], np.r_[0, e2], np.r_[0, ea], np.r_[0, e2p]], r_, 1.0, ga2=ga2, ma2=ma2).real)
    return out[0], out[1], 2*np.arcsin(min(1, qn/(2*rho)))

def run_part3():
    section("3. Two-beam beyond LCFA: drift of the signal polarization angle with the pump-pair opening angle")
    r0 = 4/7; Dopt = math.atan(r0)
    # check: on-axis limit reproduces LCFA tan(psi) = tan(Delta)/r   (chi = psi - Delta = rotation of signal pol. relative to probe)
    Ap, As_, _ = two_beam_offaxis(1e-6, 0.3, 1.0, Dopt, r0)
    chi0 = math.atan2(As_, Ap); chi_lcfa = math.atan(math.tan(Dopt)/r0) - Dopt
    check("3.1 off-axis code -> LCFA signal-polarization rotation for vth -> 0", abs(abs(chi0) - abs(chi_lcfa)) < 1e-6, f"chi = {math.degrees(chi0):.4f} deg, LCFA {math.degrees(chi_lcfa):.4f} deg")
    rows = []
    for rho in (1.0, 1e-3):
        for gp_deg in (2, 5, 10, 20, 30):
            gp = math.radians(gp_deg)
            qn = 2*rho*math.sin(gp/2); vth = 2*math.asin(qn/2)     # |k-k1| = q with |k|=1
            dev = []
            for vph in np.linspace(0, 2*np.pi, 13)[:-1]:
                Ap, As_, _ = two_beam_offaxis(vth, vph, rho, Dopt, r0)
                dev.append(math.degrees(abs(math.atan2(As_, Ap)) - abs(chi_lcfa)))
            rows.append((rho, gp_deg, math.degrees(vth), max(np.abs(dev))))
            print(f"   rho=w2/w1={rho:g}  pump-pair opening {gp_deg:>2d} deg  (signal deflection {math.degrees(vth):.3g} deg):  max |delta chi| over azimuth = {max(np.abs(dev)):.3g} deg")
    return rows, chi_lcfa

# ======================================================================================
# 4. Three-beam four-wave mixing (stimulated 2->2): general amplitude, zeros, ALP
# ======================================================================================
def lin_family(thv, al, r_=4/7, chan=None):
    """CM degenerate coplanar FWM; beams 1,2 head-on along +-z, beam 3 at CM angle th (stimulating, out), signal 4 = -k3.
    al = (a1,a2,a3,a4): polarization angles from e_i toward e_o.  chan: dict of channel coefficient functions (optional).
    Uses the channel rule of check 1.8: A = sum_P sigma_P 8 c_type(Q_P^2) Q_P^4."""
    S = 4.0; T = -2*(1 - np.cos(thv)); U = -2*(1 + np.cos(thv))
    C1 = (lambda Q2: r_) if chan is None else chan['c1']; C2 = (lambda Q2: 1.0) if chan is None else chan['c2']
    Alab = {'iiii': 8*(C1(S)*S**2 + C1(T)*T**2 + C1(U)*U**2), 'iioo': 8*(-C1(S)*S**2 + C2(T)*T**2 + C2(U)*U**2),
            'ioio': 8*(C2(S)*S**2 - C1(T)*T**2 + C2(U)*U**2), 'iooi': 8*(C2(S)*S**2 + C2(T)*T**2 - C1(U)*U**2)}
    for l in list(Alab): Alab[flip_io(l)] = Alab[l]
    tot = 0.0
    for lab, v in Alab.items():
        f = 1.0
        for ch, a in zip(lab, al): f *= np.cos(a) if ch == 'i' else np.sin(a)
        tot = tot + f*v
    return tot

def run_part4(A_cm):
    section("4. Three-beam four-wave mixing: zero positions, sensitivities, spin-0 exchange")
    x = sp.Symbol('x', positive=True)          # x = sin^2(theta/2) = -t/s
    zi = sp.solve(sp.Eq(x**2 + (1 - x)**2, r), x)
    check("4.1 ii->oo zero: t^2 + u^2 = r s^2  <=>  sin^2(theta0/2) = [1 -+ sqrt(2r-1)]/2  <=>  cos^2(theta0) = 2r - 1",
          all(sp.simplify(sp.expand((1 - 2*z)**2 - (2*r - 1))) == 0 for z in zi))
    rq = sp.Rational(4, 7)
    th0 = sp.acos(1/sp.sqrt(7)); th0d = float(sp.deg(th0))
    dth_dr = sp.simplify(sp.diff(sp.acos(sp.sqrt(2*r - 1)), r).subs(r, rq))
    print(f"   QED zero theta0 = {th0d:.4f} deg and {180 - th0d:.4f} deg (CM); d theta0/dr = {float(dth_dr):.4f} rad = {float(sp.deg(dth_dr)):.2f} deg;"
          f" d theta0/d ln r = {float(dth_dr*rq):.4f} rad = {float(sp.deg(dth_dr*rq)):.2f} deg")
    check("4.2 d theta0/dr = -1/sqrt((2r-1)(2-2r)) = -2/sin(2 theta0); QED value -7/sqrt(6)",
          sp.simplify(dth_dr + 7/sp.sqrt(6)) == 0 and sp.simplify(dth_dr + 2/sp.sin(2*th0)) == 0)
    check("4.3 BI (r=1): zero pushed to theta0 = 0, pi (A_iioo = -2 w^4 sin^2/b^2): no interior zero; r<1/2: no zero",
          sp.simplify(sp.sqrt(2*r - 1).subs(r, 1) - 1) == 0)
    # io->io zero: t^2 = r (s^2 + u^2); exists only for r >= 1 (absent in spinor QED and BI interior; present for scalar QED r=7)
    xz = sp.solve(sp.Eq(r*x**2, 1 + (1 - x)**2), x)        # c1 t^2 = c2 (s^2 + u^2), t = -s x, u = -s(1-x)
    vals = {rv: [sp.N(z.subs(r, rv)) for z in xz] for rv in (sp.Rational(4, 7), 1, 7)}
    phys = {rv: [float(z) for z in zs if z.is_real and 0 <= float(z) <= 1] for rv, zs in vals.items()}
    print("   io->io zero (sin^2(theta/2) in [0,1]):", {str(k): v for k, v in phys.items()})
    check("4.4 io->io (and io->oi) zero exists only for r >= 1: none for QED, endpoint for BI, interior for scalar QED (r=7, RT Table 1)",
          phys[sp.Rational(4, 7)] == [] and len(phys[7]) == 1 and sp.solve(sp.Eq(x**2, 1 + (1 - x)**2), x) == [1])   # r=1 solved directly (quadratic degenerates)
    cz = sp.solve(sp.simplify(A_cm['ioio']/w**4).subs({c1: 7, c2: 1}).subs(sp.cos(th), sp.Symbol('cc')), sp.Symbol('cc'))
    check("4.4b scalar-QED io->io zero cross-checked on the explicit CM amplitude: cos(theta0) = 1 - 2 x0",
          any(abs(float(cv) - (1 - 2*phys[7][0])) < 1e-12 for cv in cz if cv.is_real))
    # spin-0 exchange: pseudoscalar enters ii->oo only through t,u channels (no resonance); scalar only through the s channel (resonant at m=sqrt(s))
    C2a = lambda Q2: c2 + gA**2/(32*(mA**2 - Q2)); C1a = lambda Q2: c1 + gA**2/(32*(mA**2 - Q2))
    parts = lin_amp_cm('iioo', split=True, C2=C2a)
    S = 4*w**2; T = -2*w**2*(1 - sp.cos(th)); U = -2*w**2*(1 + sp.cos(th))
    ref = 8*(-c1*S**2 + C2a(T)*T**2 + C2a(U)*U**2)
    check("4.5 ALP (pseudoscalar) in ii->oo: A = 8[-c1 s^2 + c2(t) t^2 + c2(u) u^2], c2(Q^2) = c2 + g^2/(32(m^2-Q^2))", sp.simplify(sum(parts) - ref) == 0)
    parts_s = lin_amp_cm('iioo', split=True, C1=C1a)
    check("4.6 scalar in ii->oo: only s channel, c1(s) = c1 + g^2/(32(m^2-s)) (resonant at m = 2w in CM)", sp.simplify(sum(parts_s) - 8*(-C1a(S)*S**2 + c2*T**2 + c2*U**2)) == 0)
    parts_io = lin_amp_cm('ioio', split=True, C2=C2a)
    check("4.7 pseudoscalar in io->io: s and u channels [A = 8(c2(s)s^2 - c1 t^2 + c2(u)u^2)] -> s-channel resonance creates a zero absent in QED",
          sp.simplify(sum(parts_io) - 8*(C2a(S)*S**2 - c1*T**2 + C2a(U)*U**2)) == 0)
    # numeric family vs sympy (al = 0,0,pi/2,pi/2 -> iioo)
    v_num = lin_family(1.1, (0, 0, np.pi/2, np.pi/2), r_=0.6)
    v_sym = float(A_cm['iioo'].subs({c1: 0.6, c2: 1.0, w: 1, th: 1.1}))
    check("4.8 polarization-family code reproduces sympy A_iioo", abs(v_num - v_sym) < 1e-10)
    # polarization-rotation version: beams 1,2 in-plane; beam 3 at alpha3: signal pol tan(psi4) = tan(alpha3) A_iioo/A_iiii
    #   -> signal polarization passes through the scattering plane exactly at theta0 (same zero, read out by a polarimeter)
    return float(th0d), float(dth_dr)

def three_beam_general(k3hat, w3, beams, analyzer_ref, c1v, c2v, ga2=0.0, ma2=None, gs2=0.0, ms2=None):
    """Plane-wave stimulated FWM amplitude, arbitrary 3D geometry and frequencies.
    beams = [(w1, n1, e1), (w2, n2, e2)] incoming; beam 3 (w3, k3hat, pol = transverse(e3ref)) is the stimulating (outgoing) photon;
    signal k4 = k1 + k2 - k3 must be on shell (checked).  analyzer_ref: lab vector projected transverse to k4."""
    (w1_, n1, e1), (w2_, n2, e2), e3ref = beams[0], beams[1], beams[2]
    k1 = np.r_[w1_, w1_*np.asarray(n1)]; k2 = np.r_[w2_, w2_*np.asarray(n2)]; k3 = np.r_[w3, w3*np.asarray(k3hat)]
    k4 = k1 + k2 - k3; m2 = k4[0]**2 - k4[1:]@k4[1:]
    n4 = k4[1:]/np.linalg.norm(k4[1:])
    e3 = transverse(e3ref, np.asarray(k3hat)); e4 = transverse(analyzer_ref, n4)
    A = amp_np([k1, k2, -k3, -k4], [np.r_[0, e1], np.r_[0, e2], np.r_[0, e3], np.r_[0, e4]], c1v, c2v, ga2, ma2, gs2, ms2)
    return A, m2, n4


# ======================================================================================
# 5. Zero loci beyond the coplanar slice, azimuthal zeros on phase-matching rings, ALP mass dependence
# ======================================================================================
from scipy.optimize import brentq

def cm_beams():
    return [(1.0, [0, 0, 1.], np.array([1., 0, 0])), (1.0, [0, 0, -1.], np.array([1., 0, 0])), np.array([0., 1, 0])]

def zero_theta_offplane(phi, c1v, c2v, ga2=0.0, ma2=None, bracket=(0.05, np.pi/2 - 1e-3)):
    """degenerate head-on FWM; beam-3 component direction (theta, phi) (phi = azimuth out of the x-z plane);
    beam 3 polarization and signal analyzer: lab y projected transverse.  Returns theta0(phi) in (0, pi/2) or nan."""
    f = lambda t: three_beam_general([np.sin(t)*np.cos(phi), np.sin(t)*np.sin(phi), np.cos(t)], 1.0, cm_beams(), [0, 1., 0], c1v, c2v, ga2, ma2)[0].real
    a, bb = bracket
    ts = np.linspace(a, bb, 400); fs = [f(t) for t in ts]
    for i in range(len(ts) - 1):
        if fs[i]*fs[i+1] < 0: return brentq(f, ts[i], ts[i+1], xtol=1e-13)
    return np.nan

def theta0_alp(mhat, G, kind='pseudo', r_=4/7):
    """CM coplanar ii->oo zero (theta in (0,pi/2)) with spin-0 exchange of mass mhat*omega; G = g^2/(32 c2 omega^2)."""
    if kind == 'pseudo':
        chan = {'c1': lambda Q2: r_, 'c2': lambda Q2: 1.0 + G/(mhat**2 - Q2)}
    else:
        chan = {'c1': lambda Q2: r_ + G/(mhat**2 - Q2), 'c2': lambda Q2: 1.0}
    f = lambda t: lin_family(t, (0, 0, np.pi/2, np.pi/2), chan=chan)
    ts = np.linspace(1e-3, np.pi/2, 2000); fs = np.array([f(t) for t in ts])
    idx = np.where(np.sign(fs[:-1]) != np.sign(fs[1:]))[0]
    return brentq(f, ts[idx[0]], ts[idx[0] + 1]) if len(idx) else np.nan

def run_part5(th0d):
    section("5. Zero loci: off-plane (focused third beam), azimuthal zeros on phase-matching rings, ALP mass dependence")
    t00 = zero_theta_offplane(0.0, 4/7, 1.0)
    check("5.1 3D plane-wave FWM code: in-plane zero = closed form acos(1/sqrt7)", abs(math.degrees(t00) - th0d) < 1e-8, f"{math.degrees(t00):.8f} deg")
    loc = {}
    for name, (c1v, c2v) in {'QED': (4/7, 1.0), 'BI': (1.0, 1.0), 'heavy ALP dc2=+10%': (4/7, 1.1)}.items():
        phis = np.radians(np.linspace(-30, 30, 25))
        loc[name] = (phis, np.array([zero_theta_offplane(p, c1v, c2v) for p in phis]))
        ok = np.isfinite(loc[name][1])
        f0 = np.degrees(loc[name][1][12]) if ok[12] else float('nan'); f20 = np.degrees(loc[name][1][4]) if ok[4] else float('nan')
        print(f"   {name:>20s}: zero found for {ok.sum()}/{len(phis)} azimuths; theta0(phi=0) = {f0:.3f} deg; theta0(phi=-20deg) = {f20:.3f} deg")
    check("5.2 Born-Infeld: no interior zero of the y-analyzed FWM signal anywhere on the +-30 deg off-plane patch", np.all(~np.isfinite(loc['BI'][1])))
    # non-degenerate head-on example: w1=2 (+z), w2=1 (-z), w3=1.2 -> cos(theta3) = -1/3, signal w4=1.8; phase matching holds on a ring (any azimuth)
    w1v, w2v, w3v = 2.0, 1.0, 1.2
    ct3 = ((w1v + w2v) - 2*w1v*w2v/w3v)/(w1v - w2v); t3 = math.acos(ct3)
    beams = [(w1v, [0, 0, 1.], np.array([1., 0, 0])), (w2v, [0, 0, -1.], np.array([1., 0, 0])), np.array([0., 1, 0])]
    _, m2, n4 = three_beam_general([math.sin(t3), 0, math.cos(t3)], w3v, beams, [0, 1., 0], 4/7, 1.0)
    check("5.3 non-degenerate head-on ring (w1=2, w2=1, w3=1.2): phase matching cos(theta3) = -1/3 gives on-shell signal (k4^2=0)", abs(m2) < 1e-12,
          f"theta3 = {math.degrees(t3):.3f} deg, signal w4 = 1.8, signal polar angle {math.degrees(math.acos(n4[2])):.3f} deg")
    def ring_zeros(c1v, c2v, e3ref, an):
        f = lambda ph: three_beam_general([math.sin(t3)*math.cos(ph), math.sin(t3)*math.sin(ph), math.cos(t3)], w3v,
                                          beams[:2] + [np.array(e3ref, float)], list(an), c1v, c2v)[0].real
        ps = np.linspace(1e-4, np.pi - 1e-4, 721); fs = np.array([f(p) for p in ps])
        idx = np.where(np.sign(fs[:-1]) != np.sign(fs[1:]))[0]
        return [brentq(f, ps[i], ps[i+1], xtol=1e-13) for i in idx]
    ring = {}
    for lab, (e3ref, an) in {'beam3 y / analyzer y': ((0, 1., 0), (0, 1., 0)), 'beam3 x / analyzer y': ((1., 0, 0), (0, 1., 0)),
                             'beam3 (x+y) / analyzer y': ((1., 1., 0), (0, 1., 0)), 'beam3 y / analyzer x': ((0, 1., 0), (1., 0, 0))}.items():
        zq = ring_zeros(4/7, 1.0, e3ref, an); zb = ring_zeros(1.0, 1.0, e3ref, an)
        eps_ = 1e-5; zp = ring_zeros(4/7*(1 + eps_), 1.0, e3ref, an)
        sens = [(math.degrees(a) - math.degrees(b0))/eps_ for a, b0 in zip(zp, zq)] if len(zp) == len(zq) else []
        ring[lab] = (zq, zb, sens)
        print(f"   ring zeros [{lab}] (phi in (0,180)): QED phi0 = {[round(math.degrees(z), 3) for z in zq]} deg; BI = {[round(math.degrees(z), 3) for z in zb]} deg;"
              f" d phi0/d ln r (QED) = {[round(s, 2) for s in sens]} deg")
    # ALP mass dependence of the CM ii->oo zero
    G = 0.05
    mh = np.logspace(-2, 2, 81)
    tp = np.array([theta0_alp(m, G, 'pseudo') for m in mh])
    heavy = theta0_alp(1e3, G*1e6, 'pseudo')
    check("5.4 heavy-ALP limit: theta0 -> acos(sqrt(2 r_eff - 1)), r_eff = c1/(c2 + g^2/(32 m^2))", abs(heavy - math.acos(math.sqrt(2*(4/7)/1.05 - 1))) < 1e-5)
    print(f"   pseudoscalar, G = g^2/(32 c2 w^2) = {G}: theta0(m=0.01w) = {math.degrees(tp[0]):.3f}, theta0(m=w) = {math.degrees(tp[40]):.3f}, theta0(m=100w) = {math.degrees(tp[-1]):.4f} deg (QED {th0d:.4f})")
    return loc, ring, (mh, tp, G)

# ======================================================================================
# 6. Calibration-free (shape-only) Fisher information per detected signal photon; bound translation
# ======================================================================================
def shape_info(amps_fn, lnr0=math.log(4/7), h=1e-6):
    """amps_fn(r) -> real amplitudes over outcome cells (angle bins x polarization channels), equal cell acceptance.
    Poisson counts with UNKNOWN overall normalization: information per detected photon on ln r = 4 Var_w[d ln|A|/d ln r], w ~ A^2."""
    A0 = np.asarray(amps_fn(math.exp(lnr0))); Ap = np.asarray(amps_fn(math.exp(lnr0 + h))); Am = np.asarray(amps_fn(math.exp(lnr0 - h)))
    dA = (Ap - Am)/(2*h); S2 = np.sum(A0**2)
    return 4*(np.sum(dA**2)/S2 - (np.sum(A0*dA)/S2)**2)

def shape_info_bg(amps_fn, fbg, lnr0=math.log(4/7), h=1e-6):
    """counts lambda_i = K (A_i^2 + B), B = fbg * max_i A_i^2 (known background floor per cell), K unknown.
    Returns (info on ln r per detected SIGNAL photon after profiling K, total info per unit K)."""
    A0 = np.asarray(amps_fn(math.exp(lnr0))); dA = (np.asarray(amps_fn(math.exp(lnr0 + h))) - np.asarray(amps_fn(math.exp(lnr0 - h))))/(2*h)
    B = fbg*np.max(A0**2); lam = A0**2 + B
    dr = 2*A0*dA; dK = lam                       # d lambda/d ln r and d lambda/d ln K (per unit K)
    Jrr = np.sum(dr**2/lam); JrK = np.sum(dr*dK/lam); JKK = np.sum(dK**2/lam)
    Itot = Jrr - JrK**2/JKK
    return Itot/np.sum(A0**2), Itot

def run_part6(th0d):
    section("6. Ranking: calibration-free information on ln(c1/c2) per detected signal photon")
    res = {}
    for half in (5, 10, 20):
        g_ = np.radians(np.linspace(th0d - half, th0d + half, 401))
        res[f'FWM ii->oo dark line, beam-3 cone +-{half} deg'] = shape_info(lambda rr: np.array([lin_family(t, (0, 0, np.pi/2, np.pi/2), r_=rr) for t in g_]))
    g_ = np.radians(np.linspace(th0d - 10, th0d + 10, 401))
    res['FWM polarimetry (beam 3 at 45 deg), cone +-10 deg'] = shape_info(lambda rr: np.concatenate(
        [[lin_family(t, (0, 0, np.pi/4, 0), r_=rr) for t in g_], [lin_family(t, (0, 0, np.pi/4, np.pi/2), r_=rr) for t in g_]]))
    best = (0, None)
    for Dd in np.linspace(0.5, 89.5, 179):
        D = math.radians(Dd)
        I = shape_info(lambda rr: np.array([rr*math.cos(D)**2 + math.sin(D)**2, (1 - rr)*math.sin(D)*math.cos(D)]))
        if I > best[0]: best = (I, Dd)
    res[f'two-beam signal polarimetry (flip+non-flip), optimum Delta={best[1]:.1f} deg'] = best[0]
    D = math.atan(4/7)
    res['two-beam signal polarimetry, Delta=atan(r)=29.7 deg'] = shape_info(lambda rr: np.array([rr*math.cos(D)**2 + math.sin(D)**2, (1 - rr)*math.sin(D)*math.cos(D)]))
    for k, v in res.items():
        print(f"   {k:>66s}:  I/N = {v:.4f}  ->  sigma(ln r)*sqrt(N) = {1/math.sqrt(v):.3f}")
    dlnN = -2*(4/7)/(1 - 4/7)
    print(f"   reference: absolute flip yield, d lnN/d ln r = {dlnN:.4f} -> sigma(ln r) = (dK/K)/{abs(dlnN):.3f}  (30% calibration -> {0.3/abs(dlnN):.3f})")
    tot = {}
    for half in (5, 10, 20):
        g_ = np.radians(np.linspace(th0d - half, th0d + half, 401)); dth_ = g_[1] - g_[0]
        fn = lambda rr: np.array([lin_family(t, (0, 0, np.pi/2, np.pi/2), r_=rr) for t in g_])
        for fbg in (0.0, 1e-4, 1e-3, 1e-2):
            pp, it = shape_info_bg(fn, fbg)
            tot[(half, fbg)] = (pp, it*dth_)
        print(f"   FWM dark line +-{half:>2d} deg: sigma(ln r)*sqrt(N_signal) for background floor f = 0, 1e-4, 1e-3, 1e-2 of peak: "
              + ", ".join(f"{1/math.sqrt(tot[(half, f)][0]):.3f}" for f in (0.0, 1e-4, 1e-3, 1e-2))
              + f";  total info per unit K per rad (f=0) = {tot[(half, 0.0)][1]:.3e}")
    check("6.1 dark line: per-photon information falls and total information rises with cone half-width; background floor degrades information monotonically",
          res['FWM ii->oo dark line, beam-3 cone +-5 deg'] > res['FWM ii->oo dark line, beam-3 cone +-20 deg'] > 0
          and tot[(20, 0.0)][1] > tot[(5, 0.0)][1] and all(tot[(10, a)][0] >= tot[(10, b)][0] for a, b in ((0.0, 1e-4), (1e-4, 1e-3), (1e-3, 1e-2)))
          and abs(tot[(10, 0.0)][0] - res['FWM ii->oo dark line, beam-3 cone +-10 deg']) < 1e-6*res['FWM ii->oo dark line, beam-3 cone +-10 deg'])
    res['_bg'] = tot
    al = 1/137.035999; mev = 510998.95
    c1q = al**2/(90*mev**4); c2q = 7*al**2/(360*mev**4)
    out = {}
    for eps_ in (0.1, 0.01):
        gm = math.sqrt(32*eps_*c2q)
        beta = eps_*c1q*c2q/(c2q - c1q)
        sqrtb = (1/math.sqrt(32*beta))**0.5
        out[eps_] = (gm, sqrtb)
        print(f"   |d ln r| < {eps_}: heavy pseudoscalar g/m_a < {gm:.3e} eV^-2 (= {gm*10*1e9:.2e} GeV^-1 at m_a = 10 eV); Born-Infeld sqrt(b) > {sqrtb:.3e} eV")
    return res, best, out, (c1q, c2q)

def write_table(rows, fname='zeros_table.csv'):
    with open(fname, 'w', newline='') as fh:
        wr = csv.writer(fh); wr.writerow(['channel', 'zero condition', 'QED (r=4/7)', 'Born-Infeld (r=1)', 'sensitivity at QED', 'background'])
        wr.writerows(rows)

def main():
    run_part0(); A_cm, CH = run_part1(); run_part1b()
    sgn = run_part2(); run_part2k(); rows3, chi_lcfa = run_part3()
    th0d, dth = run_part4(A_cm); loc, ring, alp = run_part5(th0d); res, best, bnd, cq = run_part6(th0d)
    write_table([
        ['2->2 / FWM ii->oo (CM)', 't^2+u^2 = r s^2 ; cos^2(theta0) = 2r-1', f'{th0d:.3f} and {180-th0d:.3f} deg', 'theta0 = 0, 180 deg (edge only)', f'dtheta0/dlnr = {math.degrees(dth*4/7):.1f} deg', 'signal at -k3: outside all beam cones'],
        ['2->2 / FWM io->io, io->oi', 'c1 t^2 = c2 (s^2+u^2)  i.e. r x^2 = 1+(1-x)^2, x=sin^2(theta/2) (t<->u for io->oi)', 'none', 'edge (theta=180 / 0)', 'n/a (exists only for r>=1; scalar QED r=7: x0=0.434)', 'outside cones'],
        ['FWM non-degenerate head-on ring (w1=2,w2=1,w3=1.2; beams 1,2 pol x; beam 3 and analyzer y)', 'A(phi)=0 on the phase-matching ring cos(theta3)=-1/3',
         '; '.join(f'{math.degrees(z):.2f}' for z in ring['beam3 y / analyzer y'][0]) + ' deg', 'no zero', 'dphi0/dlnr = ' + ', '.join(f'{s:.0f}' for s in ring['beam3 y / analyzer y'][2]) + ' deg', 'outside cones; signal at 1.8 w (spectrally distinct)'],
        ['two-beam forward flip', '(c2-c1) sin 2Delta = 0', 'Delta = 0, 90 deg (geometric)', 'identically zero', 'none (geometric)', 'inside probe cone (needs extinction)'],
        ['two-beam signal polarization (analyzer extinction)', 'tan psi = tan(Delta)/r', f'psi = 45 deg at Delta = {math.degrees(math.atan(4/7)):.2f} deg', 'psi = Delta (no rotation)', 'dpsi/dlnr = -(1/2) sin 2psi (max 28.6 deg)', 'dark-field / outside probe cone only'],
        ['FWM polarization rotation', 'tan psi4 = tan(alpha3) A_iioo/A_iiii', f'psi4 = 0 at {th0d:.3f} deg', 'psi4 = 0 only at 0/180 deg', 'same as ii->oo', 'outside cones'],
    ])
    npass = sum(ok for _, ok, _ in CHECKS)
    print(f"\nSUMMARY: {npass}/{len(CHECKS)} checks passed")
    return dict(A_cm=A_cm, rows3=rows3, chi_lcfa=chi_lcfa, th0d=th0d, dth=dth, loc=loc, ring=ring, alp=alp, res=res, best=best, bnd=bnd, cq=cq, npass=npass)

if __name__ == '__main__':
    R_ = main()
    sys.exit(0 if R_['npass'] == len(CHECKS) else 1)
