# Sensitivity and comparison track: does the FWM "dark line" survive realistic conditions?

**Verdict: CONDITIONAL.** With realistic focusing (all three beams at f/2), the zero of the ii→oo four-wave-mixing amplitude survives. Its depth is ≤10⁻⁴ of the peak, including pointing and timing jitter. It carries about six times more calibration-free information per detected photon than the published polarization-ratio method. At a two-arm 10-PW-class facility it reaches 10% on r = c₁/c₂ in about 45 shots and 1% in about 110–170 shots. That is 2–3 h at ELI-NP, versus 10⁹ shots for the ratio method with HIBEF backgrounds demonstrated to date.

These numbers rest on five conditions:
1. Non-planar geometry. The planar layout of the theory track must be abandoned, as explained below.
2. An o-polarization analyzer.
3. Detected background ≲ 20 photons/shot. This needs either the three-colour (3ω, spectrally separated) variant or ~30-fs co-timed gating.
4. Pointing jitter ≲ 0.3 µm and timing jitter ≲ 5 fs, or per-shot jitter modelling. Without either, the fit is biased by 0.6% rms, which forbids a two-loop test.
5. Confirmation of the signal yields (0.4–2 photons/shot) by the beam-simulation track. They are provisional.

Against the *idealized* ratio method of Karbstein et al. (2022), which assumes zero background, the dark line is equal per shot (σ(ln r) ≈ 0.11 per shot for both). It is not better per shot. It is roughly 60× slower in wall-clock time because the lasers fire at 1/min rather than 1 Hz. Born–Infeld and ALP reach is not competitive with existing limits.

All numbers below come from `sensitivity.py` ({{artifact:b3ae1899-621a-4c7d-920b-965ff8925861}}) with `sensitivity_core.py` ({{artifact:f7b49a51-4c9e-426e-b44b-8b37339a3f5e}}) and `darkline_lib.py` ({{artifact:a63b71a4-d3a2-47e4-a8ba-f87033bae83a}}). Full table: `sensitivity_tables.csv` ({{artifact:a3d53b60-5188-44df-9614-e689434001ff}}). Facility yields: `facility_yields.csv` ({{artifact:6d44bcf4-1de3-4398-83ef-e68cb67889d9}}). Jitter realizations: `jitter_results.csv` ({{artifact:8d54d0f4-8e57-4bff-b369-bd85eeb5e3c6}}). Amplitude maps: `darkline_maps.npz` ({{artifact:05baf527-9613-4092-b58e-bc036d9d3196}}).

---

## 1. Residual novelty check

Sources: full PDFs from arXiv, read in targeted sections by keyword passages around polarization, zero, null, vanish and minimum. In addition, 12 INSPIRE full-text queries and 4 arXiv API queries were run.

| Paper | What it says about polarization nulls / zeros | Uses a c₁/c₂-dependent zero as observable? |
|---|---|---|
| Gies, Karbstein, Klar, PRD 106, 116005 (2022), arXiv:2205.15684 | Two optical beams at ϑ_col > 90°. The pump polarization β₂ = 90° maximizes the polarization-insensitive signal; β₂ = 45° is used for birefringence. The flipped signal is studied versus polarimeter purity P = 10⁻¹…10⁻¹⁰. Background is modelled as the Gaussian far field of the drivers (their Eqs. 12, 17); scattering off chamber walls is noted as an additional background. | No |
| Gies, Karbstein, Seegert, PRD 97, 076002 (2018), arXiv:1712.06450 | Three-beam numerics with fixed polarizations (e_y, e_z, e_x; and all-y for the in-plane cases of Table II). Notes that for suitable polarizations the signal polarization allows extra polarization filtering. No zero is discussed. | No |
| King, Hu, Shen, PRA 98, 023817 (2018), arXiv:1805.03688 | Three signals: polarization change, wave-vector change and frequency change. About 80% of three-beam photons are scattered into the other polarization (optical case). XFEL side peaks sit at ≈0.16 mrad and are all ε′⊥. The only "zero" is the kinematic s = t = u = 0 channel. | No |
| Lundin et al., PRA 74, 043821 (2006), hep-ph/0606136 | Gives the general 2D geometric factor G₂d (Eq. A2) for arbitrary X, Y (their "Born–Infeld-type" coefficients). The polarization dependence is called a "fingerprint". One 2D set-up "nearly vanishes at minimum" in its polarization dependence. **Our check:** their G₂d with X = 1, Y = 7, polarizations (γ₁, γ₂, γ₃) = (π/2, π/2, 0) and k₁ = −k₂ vanishes at φ₃ = 67.80° (grid), the same zero. The zero is therefore *implicit* in a published formula, but it is not identified, not tied to X/Y, and not used. | No (closest prior art; must be cited) |
| Rinderknecht et al. (NSF OPAL), arXiv:2503.21856 | The polarization metric 𝓛 (Eq. 16) is *maximized*; the one-colour optimum is (45°, 45°, 45°). BI is bounded from the excess absolute yield (Eqs. 18–25), giving M_BI ≳ 70 MeV. It **rejects the planar geometry** because the signal counter-propagates into beam 3's optics, which would need ~10¹⁹ discrimination. **Our check:** OPAL's optimum configuration is a pure-c₂ channel. The c₁ part of the amplitude is 3.7×10⁻¹⁵ against 13.7 for the c₂ part, so its absolute yield carries no information on r at fixed c₂. | No |
| INSPIRE full text ("dark line", "angular zero", "1/√7", "four-wave mixing" + "low-energy constants", "stimulated photon-photon scattering" + "cancel", …) and arXiv abstracts | Nothing found that uses an angular zero or null as a c₁/c₂ observable. Newly surfaced and relevant: Pohle et al. arXiv:2606.07460 (homodyne gating, background −3 to −4 orders); Watt et al. PLB (2025), arXiv:2407.12915 (γγ bound at √s ≈ 1 MeV); Fouché–Battesti–Rizzo PRD 93, 093020 (2016; NLED limits, abstract only). | No |

**Novelty status:** unchanged at PARTIAL→GO for the dark-line *observable*. Two caveats must enter the manuscript. First, the zero is implicit in Lundin 2006 Eq. (A2) and in Ahmadiniaz 2023 Eq. (A4). Second, OPAL documents the extraction problem of the planar geometry.

**Independent re-derivation:** the vacuum-emission (P, M current) route was implemented from scratch in `sensitivity_core.py`. It reproduces A_iioo ∝ −[−c₁s² + c₂(t² + u²)] to 10⁻¹⁵, the zero at 67.79235° (theory: 67.79235°), a vanishing "i" output in-plane, and no interior zero for BI.

## 2. Geometry correction (important for the manuscript)

The theory track's candidate B, with k₁ = −k₂ and the signal along −k₃, is exactly the planar configuration that OPAL rejects. There the signal returns into beam 3's focusing optic with the same frequency and the same (o) polarization.

**Fix:** use OPAL's non-planar phase-matching cone, with k₁, k₂ at half-angle φ about x̂ and k₃ on the cone at azimuth χ₃. The CM boost is along x̂ and θ_CM = χ₃. The polarization roles are: "i" is azimuthal about x̂ (x̂ × n), and "o" is meridional. Setting χ₃ = 67.792° places the zero on the beam-3 axis for any φ (verified for φ = 45°, 60°, 71.5°).

- One-colour (φ = 71.5°): the signal is 37.0° from −k₃ and ≥ 63.9° from every forward beam axis.
- Three-colour (2ω, 2ω, ω → 3ω, φ = 57°): the zero is at χ₃ = 5.65°. The 3ω signal is 28.9° from −k₃ and 44.3° from beam 2.

BI has no zero in either family.

## 3. Signal model and validation (provisional yields)

The model is an exact superposition of vector plane waves with paraxial Gaussian spectral weights. Each k-component has its own transverse polarization. The amplitude is A(k) = 2π E₁E₂E₃ π^{3/2} w₃² T₃ ⟨g₃(k₁ + k₂ − k) C(k₁, k₂, k₃; k) δ(ΔE)⟩ (Monte Carlo over k₁, k₂, 2×10⁴ samples), and dN/d³k = ω|A|²/(16π³). This is equivalent to OPAL Eq. (11).

**Benchmark:** with OPAL Table I pulse energies (119.7/119.7/266 J, 20 fs, f/2, 0.9 µm, polarizations 315°/135°/45°) the model gives N = 1992 photons/shot against 2097 in OPAL (−5%). The spectrum is 1.41 ± 0.071 eV (OPAL 1.383 ± 0.064). The fraction within 9.8°/19.4° is 0.44/0.87 (OPAL 0.50/0.90). OPAL's tabulated intensities correspond to E₀² (instantaneous peak); we use cycle-averaged I = E₀²/2 consistently with the energies.

**Dark-line configuration** (OPAL energies, QED): 2.21 photons/shot with the o-analyzer and 6.50 without. BI-like r = 1 would give 190. Analyzer-free detection is filled by the off-plane i-component.

**Information** (normalization K profiled; one-colour/three-colour maps):

| | σ(ln r)·√N_sig |
|---|---|
| Plane-wave idealization (theory track, ±10° cone) | 0.031 |
| Focused f/2, o-analyzer, perfect resolution | 0.045 / 0.055 |
| … 1°/2°/4° angular resolution (1c) | 0.047 / 0.051 / 0.060 |
| … no analyzer (1c / 3c) | 0.121 / 0.660 |
| Zero offset from beam-3 axis by 7°/14° (1c, o) | per-shot σ 0.049 / 0.092, vs 0.030 centred (centring is optimal) |
| Ratio method, per ⊥ photon (N∥ ≫ N⊥), B = 0 | 0.295 (= 1/3.394) |
| Two-beam signal polarimetry (theory track) | 1.0 |

**Toy Monte Carlo** (Poisson maps, 30% lognormal per-shot K, flat background with fitted level, profile likelihood):
- 20 signal photons, B = 0: MC σ = 0.0113 against Fisher 0.0100.
- 200 photons, B/S = 10: 0.0097 against 0.0084.
- 2000 photons, B/S = 10: 0.0030 against 0.0026.
- 20 photons, B/S = 10: the estimator is not yet asymptotic (×3).

The tables therefore use σ_Fisher × 1.15 and require ≥ 20 (B < S) or ≥ 200 (B ≥ S) signal photons.

**Systematics:**
- *Polarization errors:* 2° tilts of beam 1, beam 3, the analyzer, or all together shift the in-plane zero by < 10⁻⁴°. This is parity protection: the admixed amplitudes have an odd number of o-legs.
- *Jitter* (8 MC realizations, per-axis Gaussian displacement of every beam plus delay):
  - σ_d = 0.3 µm, σ_t = 5 fs: yield K = 0.45–0.79 (mean 0.63, 23% spread); ln r bias −0.15% … −0.90% (rms 0.57%).
  - σ_d = 0.6 µm, σ_t = 10 fs: K = 0.016–0.57; rms bias 1.86%.
  - The zero stays dark (min/max ≤ 10⁻⁴) in all realizations. The bias is one-signed (negative), so per-shot modelling as in the EuXFEL analysis (arXiv:2611.04531) could correct most of it; this is not demonstrated here.

## 4. Detection and background model (with sources)

- *Facility parameters (retrieved):*
  - ELI-NP HPLS: 2 arms × 10 PW, 243 J, < 23 fs, 1 shot/min (HPLSE 2020, 2022).
  - NSF OPAL design: [11.25, 11.25, 25] PW, 20 fs, ~5 min/shot (arXiv:2503.21856).
  - Apollon: goal 150 J/15 fs at 1/min; demonstrated F1 45 J/22 fs (arXiv:2412.09267).
  - CoReLS: 83 J, ~20 fs, 0.1 Hz.
  - ZEUS: 75 J, 25 fs (3 PW), 1/min; currently operating at 2 PW.
  - ELI-Beamlines L4 ATON: 1.5 kJ, 150 fs, 1/min; wavelength assumed 1.06 µm (not retrieved).
  - HIBEF ReLaX: 4 J/23 fs/0.5 Hz used in the 2026 run; 8 J/1 Hz published (arXiv:2611.04531); 4.8 J/30 fs in the LoI table (arXiv:2405.18063).
  - EuXFEL: 1.1×10¹¹ photons at 8.766 keV in the 2026 run; 2×10¹¹ self-seeded / 10¹² SASE in the LoI.
- *Beam splitting:* two-arm facilities use beams 1 and 2 = 0.45 × arm A and beam 3 = arm B (as OPAL). Single-beam facilities use thirds with 0.9 efficiency. SHG efficiency is 0.6 (OPAL estimate).
- *Driver far field:* the paraxial Gaussian tail (GKK 2022 Eq. 17) is not physical beyond the geometric f/2 cone of hard-aperture beams. B0 = 0 is the ideal case.
- *Realistic stray light:* CALA-like numbers from Pohle et al. (arXiv:2606.07460) are 10⁴–10⁵ static-scatter photons per shot, spread over ≲ 100 ps, plus O(10) rest-gas photons. 30-fs co-timed gating leaves O(10) + O(10). Scenarios:
  - B1 = 20 × 0.5 (analyzer) = 10/shot (1c);
  - B2 = 10⁵ × 0.5 (ungated, 1c);
  - three-colour adds ≥ 10³ spectral rejection (OPAL: 4H-SiC, visible rejection > 10³), giving B1 = 0.01 and B2 = 50.
  - OPAL warns that harmonic generation in optics at the ~10⁻¹⁷ level could dominate; this is not modelled.
- *Detection efficiency:* η = analyzer 0.9 × collection 0.8 × QE, with QE ≈ 0.6 at 800 nm (sCMOS, from 2606.07460) and > 0.5 at 300 nm (4H-SiC, OPAL). This gives 0.43 (1c) and 0.36 (3c). Angular resolution is 1° (2° costs about 10%).
- *Ratio-method backgrounds* (measured at HIBEF, arXiv:2611.04531):
  - ⊥ channel: 0.4636 photons/shot (Fano 1.97), against an expected QED signal of 2.90×10⁻⁷;
  - ∥ channel: 7193/shot (dark-field leakage 6.5×10⁻⁸ of N_X);
  - total ⊥ transmission 4.2×10⁻¹²;
  - 2751 pump-on shots gave R_up = 7×10⁴.
  - LoI best case (f/1): N⊥ = 6.2×10⁻⁴/shot after losses of 0.014; purity record 10⁻¹¹.
- *Candidate A (Bragg side peak):* Macleod–King give 10⁻⁵–10⁻¹ signal photons per collision for current parameters, and a Gaussian divergence background of e⁻⁸⁷⁰ ≈ 0. Ahmadiniaz 2023 give O(10⁻⁶)/shot. The realistic proxy is the measured dark-field leakage, 7.2×10³/shot.

## 5. Equal-footing comparison: shots needed

The headline row uses the B1 background, the 0.3 µm/5 fs jitter floor (0.57%), η and 1° resolution. "3c" is three-colour. The full grid (B0/B1/B2 × stat-only/with-floor × 8 facilities × 1c/3c) is in the CSV.

| Facility | Variant | Detected S/shot | σ(ln r)/shot | Shots 10% | Shots 1% | Hours 1% |
|---|---|---|---|---|---|---|
| NSF OPAL (design) | 3c | 0.535 | 0.096 | 37 | 137 | 11.4 |
| NSF OPAL (design) | 1c | 0.606 | 0.225 | 330 | 748 | 62 |
| ELI-NP HPLS 2×10 PW | 3c | 0.446 | 0.106 | 45 | 165 | 2.8 |
| ELI-NP HPLS 2×10 PW | 1c | 0.470 | 0.286 | 425 | 1.2×10³ | 20 |
| ELI-Beamlines L4 ATON | 3c | 0.0475 | 0.342 | 421 | 1.73×10³ | 28.9 |
| Apollon (10 PW goal) | 3c | 0.0279 | 0.464 | 716 | 3.18×10³ | 53 |
| CoReLS 4 PW | 3c | 0.00305 | 2.1 | 6.55×10⁴ (200-photon minimum) | 6.55×10⁴ | 182 |
| ZEUS 3 PW | 3c | 0.00161 | 3.58 | 1.24×10⁵ | 1.89×10⁵ | 3.15×10³ |

With ungated background (B2), ELI-NP needs about 6×10³ (3c) to 3.7×10⁶ (1c) shots for 1%. **Spectral separation or co-timed gating is mandatory.**

| Method (published geometry) | Scenario | σ(ln r)/shot | Floor | Shots 10% | Shots 1% |
|---|---|---|---|---|---|
| (ii) Ratio N⊥/N∥ (Karbstein 2022 Eq. 5), HIBEF | 2026 demonstrated backgrounds | 6.7×10⁶ | 2% calib → 0.59% | 4×10¹⁵ | 7×10¹⁷ |
| (ii) | LoI best current f/1 | 496 | 0.59% | 2.5×10⁷ | 3.8×10⁹ |
| (ii) | Karbstein 2022 idealized (10 J, f/1), purity/leakage backgrounds | 0.672 | 0.59% | 45 | 6.9×10³ |
| (ii) | Karbstein 2022 idealized, B = 0 | 0.108 | 0.59% | 1.2 | 179 |
| (iii) Absolute yield, \|d ln N/d ln r\| = 2.667 | K known to 30% / 10% | stat ≈ 0 | 11.2% / 3.75% | ∞ / 1 | ∞ / ∞ |
| (A) Pump-polarization null scan, HIBEF 1 Hz | S_max = 10⁻³, B = 0, 5% drift | 24.8 | 0.87% | 6.2×10⁴ | 2.5×10⁷ |
| (A) | S_max = 10⁻⁵, B = 0 | 248 | 0.87% | 6.2×10⁶ | 2.5×10⁹ |
| (A) | S_max = 10⁻³, B = 7.2×10³ | 6.4×10⁴ | 2.1% | 4×10¹¹ | ∞ |

Notes on these rows:
- The 2% ⊥/∥ efficiency-calibration floor for method (ii) is an assumption; no number was retrieved.
- σ_K = 30% is the theory-track assumption. Our jitter runs give a 23% K spread at 0.3 µm/5 fs, so ≥ 20% is realistic without per-shot modelling.
- *Two-loop QED target:* r_2-loop/r_1-loop gives Δln r = ln[(1 + 40α/9π)/(1 + 1315α/252π)] = −1.78×10⁻³ (coefficients from Karbstein PRL 129 (2022) Eq. 2). A 3σ test needs σ(ln r) = 0.059%. That requires 3.2×10⁴ ELI-NP 3c shots (stat only, 529 h of beam at 1/min). It is impossible with the uncorrected 0.57% jitter floor.
- Candidate A is no better than Macleod–King Eq. (33). Both require the normalization to be stable between settings: a 5% drift biases ln r by 0.87% at δ = 20°. Candidate A should be dropped as a headline.

Figure: `method_comparison.png` ({{artifact:cef00377-4e06-4712-ac7c-8f84eb78e817}}). Panel (a) shows the angular map with the zero for QED and for r ± 10%. Panel (b) shows information per photon against background. Panel (c) shows shots for 1%.

## 6. New-physics reach (honest)

Projected σ(ln r) values:
- ELI-NP 3c, 1000 shots (17 h), with the jitter floor: **0.66%**.
- OPAL 3c, 3000 shots (OPAL's campaign scale), stat only: **0.18%**.

Bounds are at 95% CL (|Δln r_eff| < 1.96σ, where r_eff is defined by the zero position).

- **Born–Infeld:** c₁,₂ → c₁,₂ + 1/(32M⁴) (OPAL Eq. 19) gives M_BI > **18.5 MeV** (ELI-NP) and **25.8 MeV** (OPAL). For comparison, OPAL projects ≳ 70 MeV from absolute yields with 10⁷ photons. Ellis–Mavromatos–You (PRL 118, 261802, 2017) report M ≳ 100 GeV from ATLAS PbPb, valid if M_BI ≫ the probed CM energy. PVLAS-type birefringence is blind to BI (OPAL text). The dark line is weaker than OPAL's projection, but it is normalization-free.
- **Pseudoscalar ALP** (enters ii→oo only through t and u, so there is no resonance): g_aγγ < 1.0×10⁻⁵ GeV⁻¹ (ELI-NP) and 5.2×10⁻⁶ GeV⁻¹ (OPAL) for m_a ≲ 1 eV. In the heavy regime, g/m_a < 3.1×10⁻¹⁵ eV⁻² per 1% on r. A scalar enters the s-channel and resonates near √s = 5.1 eV (bandwidth-averaged, dashed curves).
- **Existing limits** (curves from AxionLimits, C. O'Hare, github.com/cajohare/AxionLimits, MIT licence; original references in file headers):
  - minimum of the CAST curve 5.7×10⁻¹¹ GeV⁻¹;
  - minimum of the PVLAS curve 6.7×10⁻⁸;
  - minimum of the SAPPHIRES curve 4.1×10⁻⁷ (laser-collision search, arXiv:2208.09880, 2409.01805);
  - globular clusters, SN1987A (arXiv:2212.09764), MUSE/VIMOS telescopes;
  - beam dumps; ATLAS (arXiv:2008.05355) and CMS (arXiv:1810.04602) PbPb.
  - The projections are 1–5 orders of magnitude weaker than existing limits at every mass shown. **The paper should present BSM sensitivity as a consistency statement, not as a discovery reach.** The scientific case is the first normalization-free measurement of the QED ratio c₁/c₂ = 4/7.

Figure: `bsm_reach.png` ({{artifact:6d85831a-92fc-432e-8c93-4b57ab04e19f}}).

## 7. Limitations and what is not checked

- Yields are from the Gaussian angular-spectrum model. It is validated against OPAL to 5% in total yield, but uses no real (flat-top, aberrated, Strehl < 1) focal spots, no pre-pulses and no plasma. **Provisional** pending the beam-simulation track.
- Jitter rests on 8 realizations at a 25×25 angular grid with a shared MC seed, so the bias statistics are provisional. Per-shot correction of the bias was not demonstrated.
- The background levels for all-optical detection are scaled from CALA numbers and were not rescaled to facility energies. The CALA beam energy was not retrieved. The polarization state of the scattered light (assumed 50% passes the analyzer) and harmonic generation in optics are not modelled.
- The Fisher/MC treatment uses a flat background with fitted level. A structured background (e.g. a halo gradient across the line) would bias the fit; not studied.
- The ratio-method channel-calibration floor (2%) and the candidate-A normalization drift (5%) are assumptions.
- The ELI-Beamlines L4 wavelength (1.06 µm) is assumed. ZEUS uses its 3-PW design value, while it currently operates at 2 PW.
- Derivative (O(ω²/m²)) and CP-odd c₃ corrections are not included. Both are negligible or zero in QED at optical frequencies, but c₃ ≠ 0 would turn the zero into a minimum.
- The scalar-ALP resonance treatment is a bandwidth average without the particle width.
- The sources for Fouché et al. 2016 and for the 2018 Ellis reference [14] were not read beyond their abstracts or titles.
- Figures were rendered in-session from the saved maps and tables. The plotting code is not inside `sensitivity.py`.

## Glossary (for the biologist co-authors)

- **Dark line:** the curve on the detector where the signal vanishes. Its position measures r = c₁/c₂ without knowing how bright the lasers were.
- **Normalization (K):** overall signal brightness, which jitters shot to shot. "Profiled" means it is fitted and discarded.
- **Fisher information:** the best achievable precision per photon.
- **One-/three-colour:** all beams at the same wavelength, or two frequency-doubled beams so that the signal appears at a new colour (3ω) that filters can isolate.
- **Jitter floor:** a bias that does not average away with more shots.
