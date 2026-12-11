# Novelty gate memo: angular zeros as calibration-free probes of c1/c2

**Verdict: PARTIAL.** The motivation behind the idea, extracting the ratio of the quartic Heisenberg–Euler coefficients without depending on intensity, focal overlap or jitter, is already published. The specific observable, the *position of a zero (null)* whose location depends on c1/c2, is not. However, that zero does not exist in the flagship head-on XFEL+laser geometry. It appears only in configurations with extra polarization freedom. The most promising remaining novelty is a polarimetry-free null of the total side-peak yield in a planar XFEL + two-optical-beam geometry where the two pump polarizations are set independently (Section 4, candidate A). It carries the same physics information as the published ratio methods. A paper built on it must therefore show a quantitative systematic or statistical advantage over those methods, not only claim one.

Conventions: L_int = c1 (F_mn F^mn)^2 + c2 (F_mn F~^mn)^2. QED: c1 : c2 = 4 : 7. Karbstein's (a, b) and Macleod–King's (c4,1, c4,2) equal (4, 7) at leading order. Ahmadiniaz et al. use (a, b = 7a), so their (4a ± b) corresponds to (c1 ± c2). Born–Infeld (BI): c1 = c2.

## 1. What is already published

### The calibration-free ratio exists

The idea of eliminating intensity and overlap uncertainties by forming a polarization ratio was stated explicitly in a PRL four years ago. [Karbstein, Ullmann, Mosman, Zepf 2022](https://doi.org/10.1103/PhysRevLett.129.061802) give, for head-on XFEL+laser collisions, c_par = [a+b+(a−b)cos2φ]² and c_perp = [(a−b)sin2φ]² (their Eq. 3). Their Eq. (5) gives N⊥/N∥ at φ = π/4 ≈ ((a−b)/(a+b))² = 9/121 (1 + 260α/(99π)). They state that this observable does not depend on intensity and is insensitive to spatio-temporal jitter and intensity fluctuations. The paper's title claim is "direct access to the low-energy constants". (Read in full.)

[Macleod & King 2024](https://doi.org/10.1103/PhysRevA.110.032216) extend this to a planar XFEL + two-optical-beam geometry with Bragg side peaks. Their Eq. (32) is N⊥/N∥ = [(c4,1−c4,2) sin2Δψ / (c4,1+c4,2+(c4,1−c4,2)cos2Δψ)]². They state that it is independent of the overlap integral I_G, the field strengths and the collision angle. Eq. (33) is a polarization-insensitive ratio N(Δψ)/N(Δψ′) of two XFEL polarization settings, which removes the need for polarimetry. Eqs. (34)–(37) give the analogous ratios for six-photon constants. They credit both routes for the two-beam case to [Mosman & Karbstein 2021](https://doi.org/10.1103/PhysRevD.104.013006). (Sections I, III, IV, VI and Appendix A read in full; II and V via keyword passages.) The 2026 EuXFEL dark-field experiment restates the same ratio ([Matheron et al. 2026a](https://arxiv.org/abs/2611.04531), preprint) and records both polarization channels. It sets the first low-energy bound, 7×10⁴ times the QED cross section at 95% CL from 2751 shots ([Matheron et al. 2026b](https://arxiv.org/abs/2610.39867), preprint).

The consequence for the manuscript: any sentence like "we propose a calibration-free determination of c1/c2" without these citations would be rejected at review.

### The zero itself is known, but only in the CM frame

The angular zero the authors rediscovered (standing-wave null sin²θ = 1/7) is the zero of the low-energy ii→oo cross section at |cos θ| = 1/√7 ≈ 0.378, i.e. θ ≈ 67.79° in the photon–photon centre-of-mass frame. It appears in Fig. 5 of [Rebhan & Turk 2017](https://doi.org/10.1142/S0217751X17500531). The same paper gives a scalar-QED io→io zero at cos θ = (4−√13)/3, and shows that BI and supersymmetric QED have M++++ = 0 and no birefringence (Sections 4–5 read). None of its 31 INSPIRE citing records, triaged by title and abstract, maps this zero to a laser-collision geometry. Of the two citing papers closest to the topic, [Ma & Li 2025](https://doi.org/10.1007/JHEP12%282025%29094) was read in targeted full-text sections and does not use it. The abstract of [Gies, Karbstein, Klar 2022](https://doi.org/10.1103/PhysRevD.106.116005) gives no indication that it does (full text not read). Ma & Li compute unpolarized total and angular cross sections for γ + laser → γγ with BI and ALP amplitudes. They find that resolving BI requires 10⁻⁴ rad angular resolution, and they make no polarization-zero argument (targeted full-text read).

### Polarization patterns as fingerprints are old

[Lundin et al. 2006](https://doi.org/10.1103/PhysRevA.74.043821) compute the four-wave-mixing geometric factor G as a function of all beam angles and polarizations. They call the polarization dependence of the yield a fingerprint of the QED process. Their Appendix A notes that BI-type Lagrangians with arbitrary coefficients change that dependence. [Tommasini et al. 2009](https://doi.org/10.1088/1126-6708/2009/11/043) design polarization-resolved phase-shift experiments to test both coefficients separately, including BI (ξ_T = 4ξ_L/7 in their notation), minicharged particles and ALPs. The NSF OPAL design study ([Rinderknecht et al. 2025](https://doi.org/10.1063/5.0272791)) introduces a polarization metric, Eq. (16). It *maximizes* that metric over polarizations and bounds the BI scale from the excess absolute yield, with c1 ∝ 4 + c_BI and c2 ∝ 7 + c_BI (Eq. 21). The ALP search proposal of [Evans & Schützhold 2024](https://doi.org/10.1103/PhysRevD.109.L091901) uses polarization choices to isolate the axion channel and scans geometry and frequency to "chart the axion propagator", but its observable is the yield.

### Zeros that do appear are symmetry zeros

Every zero discussed in this literature sits at a polarization or collision angle fixed by symmetry, independent of c1/c2. Examples: N⊥ = 0 at Δψ = 0, π/2 ([Macleod & King 2024](https://doi.org/10.1103/PhysRevA.110.032216) Eqs. 30, 36), and the flip coefficient (1−cos ϑ)² sin²[2(β1+β2)] for two-beam collisions ([Karbstein & Schütze 2025](https://doi.org/10.1103/bmxl-776l) Eq. 22). The *filling* of such symmetry zeros by beam divergence is already documented. Karbstein & Schütze find a ~6× paraxial overestimate of the flip yield for equal parallel-polarized beams. [Schütze et al. 2024](https://doi.org/10.1103/PhysRevD.109.096009) report an analytically vanishing N⊥ suppressed by at least two orders of magnitude in the full calculation.

## 2. Answers to the two gate questions

(a) *Does any paper identify an angular zero of a polarization-resolved signal channel in a realistic collision geometry whose position depends on c1/c2?* No paper found does so explicitly. The closest is [Ahmadiniaz et al. 2023](https://doi.org/10.1103/PhysRevD.108.076005), Eq. (A4), for a general planar XFEL + two-laser geometry: F ∝ (4a+b) cos(α1+α2) cos(αin−αout) + (4a−b) cos(α1−α2+αin+αout). Ratio-dependent nulls are implicit in this formula, but the paper uses polarization choices only to isolate a and b (its Eq. 12). It never discusses zeros (read in full).

(b) *Does any paper use the zero's position, rather than the absolute yield, as a calibration-independent observable of c1/c2, BI or ALPs?* No. The calibration-independent *goal* is achieved in print by ratios (Section 1), not by null positions.

## 3. Physics check behind the verdict (own derivation from published amplitudes; sympy-verified, to be re-derived by the theory track)

Head-on XFEL+laser: c_par = 0 requires cos2φ = −(c1+c2)/(c1−c2) = 11/3 > 1. So there is no c1/c2-dependent zero in the geometry used by BIREF@HIBEF and the dark-field experiments. The only zeros are the symmetry zeros of N⊥. The authors' headline must not claim a zero there.

Planar XFEL + two optical beams, using Ahmadiniaz Eq. (A4) with Σ = α1+α2 and D = α1−α2, and summing both outgoing polarizations:
N_total ∝ (c1+c2)² cos²Σ + 2(c1²−c2²) cosΣ cos(D+2αin) + (c1−c2)².
Minimizing over the probe angle αin gives (|(c1+c2)cosΣ| − |c1−c2|)². This vanishes when

  cos Σ0 = |c1 − c2| / (c1 + c2),   with sin(D + 2αin) = 0.

- QED leading order: cos Σ0 = 3/11, Σ0 = 74.17°. With the O(α) coefficients of Karbstein Eq. (2): Σ0 = 74.12°.
- BI (c1 = c2): Σ0 = 90°.
- BI correction c1, c2 → 4 + c_BI, 7 + c_BI: dΣ0/dc_BI = 2.95° per unit c_BI. OPAL quotes 10⁻⁴ < c_BI < 10⁻¹ for 20–200 MeV, so the shift is ≤ 0.3°.
- Heavy pseudoscalar ALP (Δc2 only; Ahmadiniaz et al. note axions modify b): dΣ0/dΔc2 = −3.94° per unit.

Numerical check: the minimum over αin of the total equals (|11 cosΣ| − 3)², with ~10⁻³⁰ at Σ0. This null is polarimetry-free and sits in a background-separated Bragg side peak. It requires the two pump polarizations to differ, a case that [Macleod & King 2024](https://doi.org/10.1103/PhysRevA.110.032216) exclude by setting ψ1 = ψ2. Caveat: it carries the same information as their Eq. (33). Its claimed advantage is that the null position does not depend on the overall normalization I_G or on relative channel efficiencies. That advantage has to be shown with a Fisher-information or Monte-Carlo comparison including shot-to-shot I_G fluctuations and focusing-induced zero filling.

## 4. Ranked fallback observables

| Rank | Observable | What is new | Prior art | Effort |
|---|---|---|---|---|
| A | Total-yield null in pump-polarization sum Σ0 (planar XFEL + two optical beams, ψ1 ≠ ψ2); cosΣ0 = \|c1−c2\|/(c1+c2) | Null as a polarimetry-free, normalization-free LEC observable; zero-filling budget from focusing and pulse shape | Eq. (A4) of Ahmadiniaz 2023 (formula only); ratio methods of Macleod & King 2024 | Medium: analytics now, vacuum-emission numerics for focused pulses |
| B | Three-beam all-optical stimulated geometry whose CM angle equals the Rebhan–Turk angle (ii→oo); null versus collision angle | First lab mapping of the 1/√7 zero; geometry scan as a c1/c2 probe | Rebhan & Turk 2017 (CM only); Lundin 2006, OPAL 2025 (maximize, never null) | High: three-beam phase matching, very low yields near the null |
| C | Zero depth/filling as a diagnostic of focusing, pulse duration and derivative corrections | Quantitative filling law versus f-number and duration | Karbstein & Schütze 2025; Schütze 2024; Heinzl–King–Mercuri-Baron 2026 (derivative corrections) | Medium; low novelty for the symmetry-zero case |
| — | Flip/non-flip ratio versus angle as the headline | — | Published (Karbstein 2022 Eq. 5; Macleod & King Eqs. 32–33) | Do not pursue as the headline |
| — | ALP-mass-dependent null shift | Null version is new | Yield versions: Evans & Schützhold 2024, Ma & Li 2025, Tommasini 2009 | Shift ~4°/unit Δc2; realistic ALP-induced Δc2 is tiny, so expect a weak bound |

Recommendation: build the paper on A, with C as its systematic-error section and B as an outlook paragraph. Present BI and ALP sensitivity honestly as weak, because the null shift is ≤ 0.3° for the c_BI range considered by OPAL. The selling point is QED c1/c2 metrology with a different systematic profile from the published ratio methods.

## 5. Papers the manuscript must cite

1. [Rebhan & Turk 2017](https://doi.org/10.1142/S0217751X17500531): origin of the 1/√7 zero.
2. [Karbstein, Ullmann, Mosman, Zepf 2022](https://doi.org/10.1103/PhysRevLett.129.061802): calibration-free N⊥/N∥.
3. [Macleod & King 2024](https://doi.org/10.1103/PhysRevA.110.032216): three-beam LEC ratios, polarimetry-free route.
4. [Ahmadiniaz et al. 2023](https://doi.org/10.1103/PhysRevD.108.076005): planar amplitude Eq. (A4).
5. [Mosman & Karbstein 2021](https://doi.org/10.1103/PhysRevD.104.013006): two-beam ratio routes.
6. [Karbstein 2018](https://doi.org/10.1103/PhysRevD.98.056010): analytic head-on flip distributions.
7. [Schütze et al. 2024](https://doi.org/10.1103/PhysRevD.109.096009): dark-field all-optical, zero suppression.
8. [Karbstein & Schütze 2025](https://doi.org/10.1103/bmxl-776l): beyond-paraxial zero filling.
9. [Matheron et al. 2026b](https://arxiv.org/abs/2610.39867) and [Matheron et al. 2026a](https://arxiv.org/abs/2611.04531): first experimental bound (preprints).
10. [Rinderknecht et al. 2025](https://doi.org/10.1063/5.0272791): OPAL three-beam design, BI bound.
11. [Lundin et al. 2006](https://doi.org/10.1103/PhysRevA.74.043821): four-wave-mixing polarization fingerprint.
12. [Tommasini et al. 2009](https://doi.org/10.1088/1126-6708/2009/11/043): polarization tests of BI, MCP and ALP.
13. [Ma & Li 2025](https://doi.org/10.1007/JHEP12%282025%29094): BI and ALP in laser-assisted light-by-light scattering.
14. [Evans & Schützhold 2024](https://doi.org/10.1103/PhysRevD.109.L091901): ALP three-beam.
15. [Fedotov et al. 2023](https://doi.org/10.1016/j.physrep.2023.01.003) and [Karbstein 2020](https://doi.org/10.3390/particles3010005): reviews.

Also recommended: [Gies et al. 2018](https://doi.org/10.1103/PhysRevD.97.076002) (three-beam numerics), [King, Hu, Shen 2018](https://doi.org/10.1103/PhysRevA.98.023817), [Dinu et al. 2014](https://doi.org/10.1103/PhysRevD.90.045025), [Heinzl, King, Mercuri-Baron 2026](https://doi.org/10.1103/8h6n-fm46), [Ellis, Mavromatos, You 2017](https://doi.org/10.1103/PhysRevLett.118.261802), [Berezin & Fedotov 2024](https://doi.org/10.1103/PhysRevD.110.016009), and [Ahmadiniaz et al. 2024](https://doi.org/10.1017/hpl.2024.70) (BIREF@HIBEF LoI).

## 6. Scope and limits of this gate

The sources were INSPIRE-HEP (title and full-text queries, citation trails of Rebhan–Turk, Karbstein 2022, Macleod–King, Ma–Li and Gies–Karbstein–Klar, plus author lists for Karbstein, Gies, Heinzl, King, Ahmadiniaz, Evans, Macleod, Seegert and Lundin), the arXiv API and web search. OpenAlex was skipped because no API key is configured. Seventeen papers were read in full or in targeted full-text sections; the rest are abstract-level (see the read_level column of the records table). Not checked:
- γγ-collider polarized-asymmetry literature (high-energy helicity analyses);
- the post-Maxwellian / PVLAS-BMV parametrizations;
- theses (Klar 2022, Sundqvist 2023, Lindner 2023);
- the OSTI 2584403 record, which was not retrieved separately (the OPAL design was read via arXiv:2503.21856; that the two are the same document is not confirmed).

The null formula in Section 3 is an own derivation from a published plane-wave amplitude. It must be re-derived independently before it is used in the manuscript.

## Glossary for non-physicist authors

- **LEC (low-energy constants):** the two numbers c1, c2 (QED 4 : 7) that set how strongly light scatters light at low energy.
- **Signal photon:** a photon emitted because the vacuum responded nonlinearly to the colliding beams.
- **Flip / ⊥ channel:** signal photons polarized perpendicular to the probe; their number ∝ (c1−c2)² in head-on collisions.
- **Null / zero:** a setting where the signal vanishes. A *symmetry* zero sits at a fixed angle; a *ratio-dependent* zero moves when c1/c2 changes, and only the latter measures physics.
- **Dark field:** an optical trick that blocks the probe's direct light so that scattered signal photons stand out.
- **Bragg side peak:** in three-beam collisions, signal photons are kicked sideways by a fixed angle, away from the probe background.
- **Born–Infeld (BI):** an alternative nonlinear electrodynamics with c1 = c2 and no vacuum birefringence.
- **ALP:** axion-like particle; a heavy pseudoscalar ALP shifts mainly c2.
