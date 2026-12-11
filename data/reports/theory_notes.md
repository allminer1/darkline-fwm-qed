# Polarization-resolved four-photon amplitudes and their angular zeros — theory notes

Companion to `theory_derivations.py` ({{artifact:c7d7e4ff-f0b2-4123-8b9f-f67f2702f6c4}}; full run output in run_log.txt {{artifact:18d49b28-d2e2-4800-9901-3e207d34428b}}; zero table zeros_table.csv {{artifact:0821e31d-a974-4831-89ed-1597de322ac0}}; figure zeros_map.png {{artifact:5b3f242f-fa11-4d4c-a992-ef2e2d91f022}}).
**Status: 39/39 automated checks pass** (`python theory_derivations.py` exits 0 only if all pass).

**Glossary (for non-physicist co-authors).** *Amplitude*: complex number whose square gives the rate of a process. *Polarization channel*: the outgoing photon's polarization selected by an analyzer. *Flip / non-flip*: signal polarization perpendicular / parallel to the probe's. *CM frame*: reference frame where the two colliding photons have opposite momenta. *Mandelstam s, t, u*: frame-independent combinations of momenta (s = squared collision energy; t, u = momentum transfers; s+t+u = 0). *Channel / pairing*: which photon pair a virtual particle connects. *LCFA / plane-wave limit*: the pump is treated locally as a plane wave. *Four-wave mixing (FWM)*: three laser beams produce a fourth (signal) beam in a direction fixed by momentum conservation (*phase matching*). *Stimulated*: the signal is emitted together with a photon into an existing laser mode, which makes it coherent and much brighter than spontaneous scattering. *Fisher information*: the best achievable inverse variance of a parameter per detected photon.

## 1. Lagrangian and normalization

(1) L = −¼ F_{μν}F^{μν} + c₁ (F_{μν}F^{μν})² + c₂ (F_{μν}F̃^{μν})²,   metric (+,−,−,−), ε^{0123}=+1, F̃^{μν}=½ε^{μνρσ}F_{ρσ}; F·F = −2(E²−B²), F·F̃ = −4E·B (check 0.1).

- QED (one loop): c₁ = α²/(90m⁴), c₂ = 7α²/(360m⁴), **r ≡ c₁/c₂ = 4/7**; Rebhan–Turk (RT) coefficients are c_i^RT = 16 c_i (check 0.3, RT Table 1).
- Born–Infeld (from RT Eq. 5): **c₁ = c₂ = 1/(32b²), r = 1** (check 0.2).
- Spin-0 exchange (optional): L_a = ½(∂a)² − ½m_a²a² + (g_a/4) a F F̃ (pseudoscalar), L_φ = … + (g_φ/4) φ F F (scalar). Tree-level exchange replaces the constants by channel-dependent coefficients

(2) c₂(Q²) = c₂ + g_a²/[32(m_a² − Q²)],  c₁(Q²) = c₁ + g_φ²/[32(m_φ² − Q²)];  heavy limit Δc₂ = g_a²/(32m_a²) (check 0.4).

(3) Amplitude (all-incoming momenta p_i, f_i = p_i∧ε_i, outgoing photon p = −k, ε → ε*):
A = Σ_{pairings (ij)(kl)} 8[ c₁(Q_ij²)(f_i·f_j)(f_k·f_l) + c₂(Q_ij²)(f_i·f̃_j)(f_k·f̃_l) ],  Q_ij = p_i+p_j.  A = −iM_RT; dσ/dΩ_CM = |A|²/(64π²s).

## 2. Plain 2→2 amplitudes (task 1c)

Linear polarizations i (in scattering plane) / o (normal), RT basis e_o = common normal, e_i = e_o×k̂. Channel-resolved result (checks 1.1, 1.8, 1.9):

(4) A_iiii = 8[c₁(s)s² + c₁(t)t² + c₁(u)u²]
(5) A_iioo = 8[−c₁(s)s² + c₂(t)t² + c₂(u)u²]
(6) A_ioio = 8[c₂(s)s² − c₁(t)t² + c₂(u)u²]
(7) A_iooi = 8[c₂(s)s² + c₂(t)t² − c₁(u)u²]
(all i↔o-swapped amplitudes equal; every amplitude with an odd number of o vanishes by parity).

**Rule:** a pairing whose two photon pairs are parallel-polarized carries c₁ (sign − if the pairs are ii and oo); a pairing whose pairs are perpendicular carries c₂. A scalar therefore enters only "parallel" channels and a pseudoscalar only "perpendicular" channels. With constant c's, Eqs. (4)–(7) are exactly RT Eqs. (14)–(18) **including sign** (check 1.3). They hold in any frame with coplanar momenta and unequal frequencies: 120 numerical evaluations agree to 1.9×10⁻¹⁴ (check 1.9). Also reproduced: RT Eq. (19) for Born–Infeld (1.4); the helicity amplitudes |A(++→++)| = 8(c₁+c₂)s², |A(++→−−)| = 8|c₁−c₂|(s²+t²+u²), |A(+−→+−)| = 8(c₁+c₂)u², |A(+−→−+)| = 8(c₁+c₂)t², A(++→+−) = 0, i.e. 16× RT Eqs. (9)–(13) (1.5); dσ/dΩ = 139α⁴ω⁶(3+cos²θ)²/(32400π²m⁸) (1.6); σ_tot = 973α⁴ω⁶/(10125πm⁸) (1.7).

## 3. Two-beam quasi-elastic channel (vacuum-emission picture; task 1a)

Probe (k₁, ε₁) absorbs one pump plane-wave component k₂ and emits into another, k₂′. Signal: k = k₁ + k₂ − k₂′.

(8) Plane-wave/LCFA limit (k₂′ ∥ k₂), **any collision angle γ**: A = 16 s² [c₁(ε₁·û)(ε·û) + c₂(ε₁·v̂)(ε·v̂)], with s = 2ω₁ω₂(1−cos γ). Here û is the transverse projection of e₂(1−n̂₁·n̂₂) + n̂₂(n̂₁·e₂), i.e. the pump E-axis seen by the probe, and v̂ = k̂₁×û (checks 2.1, 2.2).
(9) With Δ = angle of ε₁ from û: non-flip = 8s²[(c₁+c₂) + (c₁−c₂)cos2Δ]; **flip = 8s²(c₂−c₁) sin2Δ**. The flip vanishes identically for Born–Infeld; for QED its only zeros are geometric (Δ = 0°, 90°) (check 2.3).
(10) **Signal polarization:** ε_s ∝ c₁(ε₁·û)û + c₂(ε₁·v̂)v̂ ⇒ **tan ψ = tan Δ / r** (ψ measured from û). Equivalently, an analyzer at ψ+90° extinguishes the signal (check 2.4). This holds for any collision angle and does not depend on intensity, overlap or pulse energy. dψ/d ln r = −½ sin 2ψ, maximal (28.6° per unit ln r) at Δ = atan r = 29.74° (where ψ = 45°).
(11) Spin-0 in the forward channel (s- and u-pairings; the t-pairing vanishes for collinear pump components): c → c + g²m²/[32(m⁴ − s²)]. The massless contributions cancel, and the s-channel resonance sits at m² = s (check 2.5).
- **Beyond LCFA** (non-collinear pump pair of opening angle γ_p; numerical, Sec. 3 of the script): the signal-polarization angle drifts from Eq. (10) by at most 0.016°, 0.103°, 0.411°, 1.66°, 3.8° for γ_p = 2°, 5°, 10°, 20°, 30° (ω₂ = ω₁). For ω₂/ω₁ = 10⁻³ (XFEL-like probe) the drifts are 0.0006°, 0.0038°, 0.015°, 0.063°, 0.148°. At 10° (optical–optical) the drift is equivalent to a 1.4% bias in ln r. This must be modelled by the focused-pulse numerics track.

**Validation against Karbstein, arXiv:1912.11698 (read in full, Sec. 3–4.2).** With his definitions P = ∂L/∂E and M := −∂L/∂B (his Eq. 32), our QED c₁, c₂ reproduce his Eq. (33) with its absolute prefactor (2.6) and Eq. (39) for head-on beams (2.7). His amplitude ε_p·P − ε_{p+1}·M (Eq. 31, ε_{p+1} = k̂×ε_p) gives exactly the Eq. (47) structure 11cos β′ − 3cos(β′ ± 2Δφ), with constant 8α²/(45m⁴) (2.8); the wrong-sign projection does not (2.9). Eq. (47) is our Eq. (9) with (c₁+c₂, c₁−c₂) ∝ (11, −3) (2.10). The flip amplitude ∝ 3 sin 2Δφ is the plane-wave vacuum-birefringence result.

## 4. Three-beam four-wave mixing (task 1b)

Stimulated amplitude S ∝ A(k₁ε₁, k₂ε₂ → k₄ε₄, k₃ε₃), where beam 3 stimulates and the signal is k₄ = k₁+k₂−k₃, on shell iff s+t+u = 0. Equations (4)–(7) give it directly for coplanar beams. A general 3D/unequal-frequency implementation is `three_beam_general`, which checks the on-shell condition.

(12) **ii→oo zero:** t² + u² = r s² (constant c's) ⇔ sin²(θ₀/2) = [1 ∓ √(2r−1)]/2 ⇔ **cos²θ₀ = 2r − 1** (CM). An interior zero exists only for ½ ≤ r ≤ 1 (check 4.1).
(13) dθ₀/dr = −2/sin 2θ₀ = −7/√6 = −2.858 rad at QED; **dθ₀/d ln r = −1.633 rad = −93.6°** (0.94° per 1% change of r) (check 4.2).
(14) io→io zero: c₁t² = c₂(s²+u²), i.e. r x² = 1+(1−x)² with x = sin²(θ/2). It exists only for r ≥ 1: none for QED, endpoint for BI, interior for scalar QED (r = 7, θ₀ = 82.44°) (checks 4.4, 4.4b).
(15) Spin-0 in ii→oo: −c₁(s)s² + c₂(t)t² + c₂(u)u² = 0. A pseudoscalar enters only through the t- and u-channels, so it has no resonance there. A scalar enters only through the s-channel and is resonant at m = √s = 2ω (checks 4.5, 4.6). In io→io, a pseudoscalar s-channel resonance can create a zero that QED lacks (check 4.7).
(16) Polarization-rotation version: beams 1 and 2 in-plane, beam 3 at angle α₃ ⇒ signal polarization tan ψ₄ = tan α₃·A_iioo/A_iiii. The signal polarization crosses the scattering plane exactly at θ₀.

## 5. Zeros table (computed values; see zeros_table.csv)

| Channel / geometry | Zero condition | QED (r=4/7) | Born–Infeld (r=1) | Sensitivity at QED | Background situation |
|---|---|---|---|---|---|
| FWM / 2→2 ii→oo (CM) | cos²θ₀ = 2r−1 (t²+u² = r s²) | θ₀ = 67.792°, 112.208° | edge only (0°, 180°) | dθ₀/d ln r = −93.6° | signal at −k̂₃, outside all beam cones |
| same, heavy pseudoscalar Δc₂/c₂ = +10% | r → r/1.1 | θ₀ = 78.616° | — | — | — |
| same, heavy scalar Δc₁/c₁ = +10% | r → 1.1 r | θ₀ = 59.530° | — | — | — |
| same, focused beam 3, off-plane azimuth φ | numeric | θ₀(φ=0) = 67.792°, θ₀(−20°) = 60.366° | no zero on ±30° patch | — | outside cones |
| FWM io→io, io→oi | c₁t² = c₂(s²+u²) | none | edge | — | outside cones |
| FWM non-degenerate head-on ring (ω₁=2, ω₂=1, ω₃=1.2; beams 1,2 pol x; beam 3 & analyzer y) | A(φ)=0 on ring cos θ₃ = −1/3 | φ₀ = 41.44°, 65.80°, 114.20°, 138.56° | no zero | dφ₀/d ln r = −203°, +153°, −153°, +203° | outside cones; signal at 1.8ω (spectrally distinct) |
| two-beam forward flip | (c₂−c₁) sin2Δ = 0 | Δ = 0°, 90° (geometric only) | identically 0 | none | inside probe cone |
| two-beam signal polarization | tan ψ = tan Δ / r | ψ = 45° at Δ = 29.74° | ψ = Δ | dψ/d ln r = −28.6° (max) | needs dark-field / off-axis detection |

ALP mass dependence at fixed coupling G = g_a²/(32c₂ω²) = 0.05 (panel c of the figure): θ₀ = 69.922° (m_a = 0.01ω), 69.214° (m_a = ω), 67.7928° (m_a = 100ω) versus QED 67.7923°. The shift saturates once m_a ≲ ω (the propagator 1/|t| takes over from 1/m_a²). The figure is deliberately illustrative: G = 0.05 is far above any realistic coupling.

![Zero loci for QED, Born–Infeld and spin-0 examples]({{artifact:5b3f242f-fa11-4d4c-a992-ef2e2d91f022}})

## 6. Calibration-free information per detected signal photon (Sec. 6 of the script)

Counts in angle/polarization cells with an unknown overall normalization K (energy, overlap and intensity calibration all profiled out). The information on ln r per photon is 4·Var_w[∂ ln|A|/∂ ln r] with weights w ∝ |A|²:
- FWM ii→oo dark line, beam-3 cone ±5°/±10°/±20° (uniform, known profile): σ(ln r)·√N = 0.015/0.031/0.063. With a uniform background floor of 10⁻² of the peak the values are 0.017/0.034/0.070. The information comes from the left/right count asymmetry around the parabolic zero (σ_θ₀ ≈ L/√(12N)). **These are idealized numbers** (plane-wave, known beam-3 angular profile, perfect angular resolution).
- FWM polarimetry (beam 3 at 45°, ±10°): σ(ln r)√N = 0.782.
- Two-beam signal polarimetry at Δ = atan r: σ(ln r)√N = 1.000. Reaching 1% on r needs about 10⁴ signal photons, compared with about 12 for the idealized dark line.
- Reference: an absolute flip yield has d ln N/d ln r = −2.667, so a 30% calibration error alone gives σ(ln r) = 0.113.

Translating a fractional precision |δ ln r| into BSM reach (computed with α = 1/137.036, m_e = 510998.95 eV):
- 10%: heavy pseudoscalar g/m_a < 6.97×10⁻¹⁵ eV⁻²; Born–Infeld √b > 1.1×10⁷ eV.
- 1%: g/m_a < 2.20×10⁻¹⁵ eV⁻² (= 2.2×10⁻⁵ GeV⁻¹ at m_a = 10 eV); √b > 2.0×10⁷ eV.

These look weak compared with existing laboratory and astrophysical limits (not retrieved here; the literature track must quantify). **The realistic scientific value is the first calibration-free measurement of the QED ratio c₁/c₂ = 4/7 itself, not a competitive BSM bound.**

## 7. Validations

Passed (39/39): 0.1–0.4 normalization/BI/heavy-limit; 1.1–1.10 RT Eqs. (9)–(19), cross sections, channel structure, Lorentz invariance, numpy-vs-sympy; 2.1–2.5 two-beam closed forms; 2.6–2.10 Karbstein Eqs. (31)–(33), (39), (47); 3.1 beyond-LCFA code → LCFA limit; 4.1–4.8 FWM zeros, sensitivity, spin-0 channels; 5.1–5.4 3D zero locus, BI absence, ring phase matching, heavy-ALP limit; 6.1 Fisher-information consistency. Failed: none.

Sources read: Rebhan & Turk, arXiv:1701.07375 (pp. 2–6 read in full, Eqs. 1–21); Karbstein, arXiv:1912.11698 (Secs. 3–4.2 read in full, Eqs. 25–49). arXiv:1807.03302 was downloaded but only its equation list was scanned; it is not used for any check.

## 8. Ranked observables

1. **Stimulated three-beam FWM ii→oo dark line.** Geometry: two counter-propagating beams of equal frequency polarized in the collision plane, plus a third beam of the same frequency polarized normal to the plane and focused so that its cone straddles θ₀ = 67.79°. The signal, emitted along −k̂₃, is normal-polarized and lies outside all beam cones. Zero: cos²θ₀ = 2c₁/c₂ − 1 (t²+u² = r s² in any frame). Sensitivity: −93.6° per unit ln r. Born–Infeld has no interior zero, a heavy pseudoscalar pushes the zero up, and a scalar pulls it down. The structure of the result is in RT 2017; using a stimulated, polarization-resolved FWM to read it out is the proposal.
2. **Azimuthal zeros on the phase-matching ring of non-degenerate head-on FWM.** These are larger lever arms (up to ±203° per unit ln r), there is no zero for BI, and the signal is spectrally separated (1.8ω in the example). Phase-matching tolerance with real bandwidths is not yet assessed.
3. **Two-beam signal-polarization angle** tan ψ = tan Δ/r, read with dark-field detection. It uses the standard high-yield two-beam channel but carries less information per photon (σ√N = 1). It is biased at O(γ_p²) by non-collinear pump components (1.4% in ln r at a 10° opening) and follows directly from Karbstein Eq. (47), so its novelty is doubtful.

## 9. Not checked / limitations

- Two-loop corrections to c₁, c₂ (no retrieved source).
- CP-odd c₃ term (RT Eq. 2), which would turn zeros into minima.
- Higher-derivative O(ω²/m²) corrections.
- Focused-pulse (Gaussian/beyond-paraxial) integration of the FWM signal, including its absolute yields.
- Phase-matching acceptance for finite bandwidth and divergence.
- Detector angular resolution and the real background spectrum.
- Novelty against Lundin et al. hep-ph/0606136, King–Heinzl 1510.08456, Ma–Li 2507.21413, the dark-field paper 2403.06762 and the others in the brief: none of these were retrieved in this track.
- Existing ALP and Born–Infeld limits: not retrieved.
