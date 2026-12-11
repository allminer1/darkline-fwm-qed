# Beam-simulation track: focused-pulse signal photons, dark-line survival, benchmark

**Verdict: CONDITIONAL.** For synchronized focused Gaussian pulses the four-wave-mixing (FWM) ii→oo dark line remains an **exact zero at every signal frequency ω₄**. The reason is symmetry: for real, unchirped spectra with common foci the signal amplitude is real. Focusing does not fill this zero. It **shifts** it, by a deterministic, computable amount:
- planar layout: −0.49° at w₁₂ = 2λ;
- OPAL non-planar cone at f/2: +0.35°, i.e. 0.34% in ln r.

The zero's angle **depends on ω₄**, at about 0.29° per spectral σ. This comes from the bandwidth-induced boost of the beam-1+2 centre-of-mass (CM) frame. A spectrally unresolved detector therefore sees a line filled to about 1% of peak, not ≤10⁻⁴.

Energy and overlap enter only through second-order shifts:
- energy: none (10⁻⁵°);
- timing ≤20 fs: ≤0.009°;
- pointing: ∝ (offset)², e.g. 0.024° at 0.25 w₁₂.

All modelled nuisances stay ≲6×10⁻⁴ in ln r, against a sensitivity of 99° per unit ln r. The information per detected photon survives realistic focusing: σ(ln r)·√N = 0.030 with an o-analyzer, against 0.031 idealized.

The conditions are:
1. A vector-beam forward model. Transverse-only paraxial or infinite-Rayleigh-length (IRL) models miss the bias entirely.
2. Spectrally resolved detection, or ω₄-modelling of the tilt.
3. The non-planar (OPAL-cone) geometry, because the planar signal re-enters beam 3.

**Glossary.**
- *Vector beam:* every plane-wave component carries its own transverse polarization; this is an exact Maxwell field.
- *IRL:* infinite-Rayleigh-length approximation (no diffraction).
- *Depth / filling:* signal at the minimum divided by the peak.
- *Bias:* shift of the zero from the plane-wave angle.
- *σ(ln r)·√N:* precision on r = c₁/c₂ per detected photon.

## 1. Method

Code: [beam_sim.py]({{artifact:0c3f435d-4b59-43b5-a0b4-1eb8e3e30c57}}). Running `python beam_sim.py` executes the vertex test, the energy-normalization test and the GKK benchmark with an assertion (passes in 31 s).

- **Theory.** The Lagrangian is L = −F²/4 + c₁(F·F)² + c₂(F·F̃)² in Heaviside–Lorentz units, with QED c₁ = α²/90m⁴ and c₂ = 7α²/360m⁴. The positive-frequency cubic polarization and magnetization at k₄ = q₁ + q₂ − q₃ is (6/8) × the trilinear-symmetric form of (E₁, E₂, E₃*), with P = ∂L/∂E and M = ∂L/∂B. The amplitude is S = √(ω₄/2)[ε*·P̃ + (k̂×ε*)·M̃], and d³N = d³k/(2π)³ |S|².
- **Vertex validation.** V·ω₁ω₂ω₃ω₄ equals A_cov/8 (the covariant four-photon amplitude of the theory track) to 1.9×10⁻¹³ for random non-coplanar, unequal-frequency kinematics. It reproduces A_iiii, A_iioo, A_ioio and A_iooi of Rebhan–Turk / the theory notes, including signs, at all angles. Its normalization equals that of Gies–Karbstein–Klar Eq. (4) (checked analytically).
- **Beams.** Each beam is an angular-spectrum superposition of on-shell plane waves with a Gaussian spectrum exp(−q⊥²w²/4 − (|q|−ω)²T²/4). It carries a focus position and time and an optional chirp, and is normalized to its exact pulse energy. Three models are available:
  - **vector**: e(q) is the transverse projection of e₀ and b = q̂×e. Each component is an exact Maxwell solution, so this model is beyond-paraxial.
  - **exact/paraxial**: |q| dispersion with fixed e₀ and b₀ (transverse-only fields).
  - **IRL**: Ω = k̂·q with fixed fields. This is the literature approximation.
- **Integration.** The momentum-conserving manifold is 5-D; energy conservation is solved exactly by Newton iteration. Two integrators are used:
  - *GH*: 5-D Gauss–Hermite in the frame of the linearized Gaussian. It is exact for IRL.
  - *nested*: 4-D Gauss–Hermite over the transverse momenta of the two non-conjugated beams, with an inner 1-D spectral integral placed by a local Laplace fit. This one is robust for f/1-class focusing (curved energy shell).

  The two agree to 4×10⁻⁶ at w = 2λ and are identical for IRL.
- **Convergence.**
  - At w₁₂ = λ the zero converges to 66.103°, 66.107° and 66.108° for n_out = 7, 9 and 11–13. At w₁₂ = 2λ it is converged to 0.001° already at n = 5–9.
  - Production scans use nested (7, 6), and (11, 8, scale 1.3) at w₁₂ = λ. The w₁₂ = λ high-order rerun changes θ_min by 0.0065°.
  - Changing the ω₄ grid from 17 to 25 points (±5σ to ±6σ) shifts θ_min by 2×10⁻⁵° and the depth by 1.3%.
  - Halving the angular grid in the benchmark changes N by 0.1%.

## 2. Benchmark (before any new result)

The benchmark is Gies, Karbstein, Klar, PRD 106, 116005 (2022) [arXiv:2205.15684], read in full in Secs. II–V. Their configuration: two 25 J beams, 25 fs FWHM, 800 nm; pump w₀ = λ, probe w = μw₀; IRL model; interference term neglected; discernible photons N_sig(A_d) with their background Eqs. (12) and (17). Our engine is run in IRL mode. Full table: [benchmark_gkk2022.csv]({{artifact:e0c5257d-443e-4aab-bc2c-0b37349752f9}}).

| ϑ_col, μ (table) | N_sig(A_d), this code | published | residual | N_bg, this code / published |
|---|---|---|---|---|
| 160°, 5.5 (I) | 5.846 | 5.839 | **+0.12%** | 0.121 / 0.118 |
| 160°, 3.8 (II) | 4.391 | 4.340 | +1.2% | 0.170 / 0.161 |
| 140°, 6.1 (I) | 1.905 | 1.898 | +0.36% | 0.036 / 0.032 |
| 100°, 7.1 (I) | 0.238 | 0.237 | +0.35% | 0.0038 / 0.004 |

- The energy normalization reproduces GKK Eq. (11) to 10⁻¹².
- Their formula gives E₀ = 8.48×10¹⁴ V/m, whereas their text prints 8.5×10¹⁵ V/m. The printed value is most likely a typo.
- `python beam_sim.py` asserts the 160°/5.5 entry on a coarser grid: 5.8404, a residual of +0.024%.

**Beyond-IRL / beyond-paraxial check at the tightest focus.** The configuration is the same, with the pump at w₀ = λ (Θ = 18°). Only the probe-forward channel is computed, on a 1°×6° grid ([beyond_paraxial_benchmark_config.csv]({{artifact:e2e223c6-bae2-4d5c-99dc-c389831305a2}})):

| model | N (ϑ<45°) | discernible |
|---|---|---|
| IRL | 18.15 | 5.97 |
| exact diffraction, transverse fields | 14.41 (−21%) | 3.70 (−38%) |
| exact vector beams | 13.54 (−25%) | 3.36 (−44%) |

IRL therefore overestimates this published yield by about 25% at f/1-class focusing. The n_out = 9 confirmation run did not finish.

## 3. Candidate B: planar three-beam FWM ii→oo dark line

**Base configuration:**
- beams 1 and 2 counter-propagate along ±z, polarized in-plane (x), with waist w₁₂;
- beam 3 is in the xz-plane at 67.79°, polarized along y, with cone Θ₃ = 10° (w₃ = 1.82λ);
- 800 nm, 25 fs, 3×100 J;
- the signal is near −k̂₃, analysed in the o (y-like) channel.

Data: [scan_focus.csv]({{artifact:f6590abc-0f8a-48f5-a149-8f9f7d25f350}}), [scan_jitter.csv]({{artifact:4be8220d-fb04-46ff-83e7-92578895a924}}), [scan_narrow.csv]({{artifact:253b2b93-6f43-4275-ae6d-887132c900d5}}), [B_inplane_cuts.csv]({{artifact:38569138-02d3-4636-97bc-051f638f5f29}}), [B_theta0_vs_omega4.csv]({{artifact:4e06dc35-de5f-462e-89d2-399ef5308a37}}), [B_detector_resolution.csv]({{artifact:f40bcfe0-fb6b-4549-ac25-64c733348b9e}}), maps [b_maps.npz]({{artifact:5f3de6e7-1052-4e15-b054-d635eb92696f}}).

**Why the zero is not filled by focusing.** With real Gaussian spectra and common foci and times, S(k₄) is real for every k₄. A real function has codimension-1 zeros, so the dark line remains an exact zero surface in (θ, β, ω₄); we find Im S / Re S = 0. Filling arises only from:
- complex phases (delays, focal offsets, chirp);
- incoherent sums over ω₄, over pixels or over shots;
- other polarization channels.

**3a. Zero position and bias versus focusing** (θ_min of the ω-integrated o-density in the plane; plane-wave value 67.792°)

| w₁₂ | Θ₃ | θ_min (°) | bias (°) | depth ρ_min/ρ_peak | θ₀ at ω₀ − 2σ / ω₀ / ω₀ + 2σ (°) |
|---|---|---|---|---|---|
| λ | 10° | 65.973 (hi-order 65.980) | −1.82 | 9.9×10⁻³ | 65.35 / 66.10 / 66.57 |
| 1.5λ | 10° | 66.978 | −0.81 | 1.1×10⁻² | 66.30 / 67.00 / 67.55 |
| **2λ** | 10° | **67.301** | **−0.49** | **8.5×10⁻³** | 66.66 / 67.30 / 67.83 |
| 3λ | 10° | 67.546 | −0.25 | 5.0×10⁻³ | 67.00 / 67.54 / 67.99 |
| 5λ | 10° | 67.692 | −0.10 | 1.3×10⁻³ | 67.36 / 67.69 / 67.96 |
| 10λ | 10° | 67.760 | −0.03 | 2.8×10⁻⁴ | 67.94 / 67.76 / 67.58 |
| 30λ | 10° | 67.778 | −0.01 | 4.3×10⁻³ | 68.72 / 67.77 / 66.93 |
| 2λ | 5° | 67.266 | −0.53 | 1.6×10⁻² | — |
| 2λ | 20° | 67.185 | −0.61 | 2.6×10⁻³ | 66.47 / 67.16 / 67.75 |
| any, transverse-only or IRL fields | — | 67.7924 | <3×10⁻⁵ | ~10⁻¹¹ | 67.79 (no ω₄ dependence) |

- **Bias is a vector-beam effect.** Leading-order paraxial and IRL fields put the zero exactly at the plane-wave angle for any focusing. The literature-standard models would therefore mislocate the line by about 0.5° (about 0.5% in ln r) at f/3.
- **Sensitivity under focusing.** dθ/d ln r = −99.4° at 2λ and −98.8° at λ, against −93.6° for plane waves. dθ/dw₁₂ = 0.38° per λ, so a 5% waist uncertainty gives δ ln r = 3.8×10⁻⁴.
- **The dark line is tilted in frequency.** θ₀(ω₄) runs from 66.30° to 68.05° over ±3σ_ω, i.e. 0.29° per σ_ω (Fig. 1c). This bandwidth-driven CM-frame boost is what sets the ~1% depth after ω-integration. At w₁₂ ≥ 10λ the slope changes sign (rigid kinematics).

**3b. Robustness** (base 2λ/10°/25 fs; shifts relative to 67.3005°)

| effect | Δθ_min (°) | depth | note |
|---|---|---|---|
| none | 0 | 8.5×10⁻³ | exact zero at each ω₄ |
| duration 10 / 30 / 50 / 100 fs | −0.16 / +0.005 / +0.008 / +0.009 | 4.2×10⁻³ / 7.1×10⁻³ / 3.3×10⁻³ / 9.4×10⁻⁴ | longer pulses: narrower ω₄ spread, less filling |
| energies (200, 50, 100) J and (10, 10, 1) J | 0 (to 10⁻⁵) | unchanged | position independent of energy |
| beam-3 delay 2 / 5 / 10 / 20 fs | +0.0001 / +0.0006 / +0.002 / +0.009 | 8.5–11×10⁻³ | amplitude becomes complex |
| beam-1 delay 5 / 10 fs | +0.001 / +0.004 | 1.1×10⁻² / 1.9×10⁻² | |
| beam-3 offset ⊥ plane 0.1 / 0.25 / 0.5 / 1.0 w₁₂ | +0.004 / +0.024 / +0.094 / +0.38 | ≈ unchanged | ∝ offset² (0.38°·f²); i-leak 0.35–7.8% |
| beam-3 offset in plane 0.1 / 0.25 / 0.5 / 1.0 w₁₂ | −0.0006 / −0.003 / −0.014 / −0.056 | 0.9 / 1.0 / 1.45 / 3.3×10⁻² | |
| beam-1 offset ⊥ plane 0.25 / 0.5 w₁₂ | +0.058 / +0.23 | ≈ unchanged | ∝ offset² |
| beam-1 offset in plane 0.25 / 0.5 w₁₂ | +0.010 / +0.042 | 6.5×10⁻² / 0.22 | strongest filler |
| polarization impurity η (amplitude; real or imaginary), beam 1 or 3, 10⁻⁶–10⁻² | 0 | o-channel unchanged | parity protection: admixtures have an odd number of o-legs and vanish in-plane |
| same, no analyzer: i-leak at the minimum | 0 | η₃: 1.0×10³ η²; η₁: 2.5×10³ η² | η = 10⁻³ → 10⁻³–2.5×10⁻³ |
| detector PSF σ = 0.25 / 0.5 / 1 / 2° | +0.0014 / +0.006 / +0.023 / +0.10 | 1.2 / 2.1 / 5.5 / 18×10⁻² | forward-modellable |

Because jitter shifts are quadratic, shot-to-shot jitter of rms σ biases the mean one-sidedly, by approximately coefficient × σ². This is estimated from deterministic offsets; the Monte-Carlo ensemble was not run. For σ = 0.25 w₁₂ (0.4 µm) the bias is 2.4×10⁻⁴ (beam 3) or 5.8×10⁻⁴ (beam 1) in ln r. The sensitivity track's one-signed jitter bias (OPAL cone, MC) is consistent in sign structure and order.

**3c. Information** (normalization profiled; Poisson; [B_fisher_planar.csv]({{artifact:3b6231b8-1eea-4a08-9b59-45aa2b286234}}), [B_fisher_planar_extra.csv]({{artifact:99b693ab-ab5a-4324-9219-0d7d881622eb}}))

| analysis | σ(ln r)·√N |
|---|---|
| idealized plane wave, ±10° cone (theory track) | 0.031 |
| focused 2λ/10°, o-analyzer, ω-integrated | **0.0295** |
| … spectrally resolved | 0.028 |
| … 1% / 10% flat background | 0.031 / 0.036 |
| … 1° PSF | 0.032 |
| … w₁₂ left free (not self-calibrated: σ_w = 8.5λ) | 0.031 |
| … no analyzer (o + i) | 0.047 |
| … only photons within ±2° / ±5° of the line | 0.016 / 0.019 per photon, but only 4% / 21% of the photons |

**3d. Yields** (planar layout)
- 3×100 J (25 fs, 2λ, Θ₃ = 10°): N_o = 0.180 and N_i = 0.097 photons/shot. Within ±1°, ±2° and ±5° of the line: 0.0028, 0.0070 and 0.0375.
- Exact scaling ∝ W₁W₂W₃. ELI-NP's two 243 J arms split into 3×162 J (hypothetical split) give **N_o ≈ 0.76/shot**. ELI-NP parameters: 243 J, <23 fs per arm (Lureau et al., HPLSE 2020); 251.3 J, 21.7 fs at 10.2 PW (HPLSE 2022).
- **Caveat:** the planar signal is the phase conjugate of beam 3. It retraces beam 3's incoming cone, with the same frequency and the same polarization, so it is not extractable at PW level. Use the OPAL cone (Sec. 4).

## 4. Cross-check with the sensitivity track on OPAL's non-planar cone (independent code)

Geometry from the sensitivity track's `darkline_lib.py`:
- k₁ and k₂ at ±φ about x̂;
- k₃ on the phase-matching cone at azimuth χ₃;
- i = x̂×n and o = n×i;
- 0.9 µm, 20 fs, f/2, energies 119.7/119.7/266 J (OPAL) or 109.35/109.35/243 J at 0.81 µm, 23 fs (ELI-NP-like).

Data: [opal_cone_crosscheck.csv]({{artifact:0825c87f-a409-4b42-874e-8baf06628c31}}), [opal_cone_cuts.csv]({{artifact:42740bf7-3dd4-4043-b1fd-2cf5bde5bb22}}), [opal_maps_yields.npz]({{artifact:459238f9-65aa-4fb9-9efd-8a78d2d1702d}}), [opal_zero.json]({{artifact:9199e5ca-ec31-43bd-93e1-6ccd03d083d6}}).

| quantity | this code | sensitivity track | status |
|---|---|---|---|
| 1c plane-wave zero χ₃ | 67.79235° (φ = 45°, 60°, 71.5°) | 67.792° | agree |
| 1c signal angle from −k₃ / from nearest forward axis (φ = 71.5°) | 37.00° / 63.86° | 37.0° / 63.9° | agree |
| 3c (2ω, 2ω, ω → 3ω, φ = 57°) zero χ₃ | 5.6473° | 5.65° | agree |
| 3c signal angle from −k₃ / from beam 2 | 28.88° / 44.27° | 28.9° / 44.3° | agree |
| BI zeros | edges only (1c); none (3c) | none | agree |
| OPAL 1c N_o / N_all per shot | 2.76 / 8.09 | 2.23 / 6.58 | **this code +24%** |
| ELI-NP 1c N_o / N_all | 2.21 / 6.63 | 1.73 / 5.22 | **+28%** |
| OPAL 3c N_o / N_all | 2.24 / 7.54 | 2.36 / 9.85 | −5% / **−23%** |
| ω-integrated o-depth across the line (1c / 3c) | 1.4×10⁻² / 9.5×10⁻³ | ≤10⁻⁴ | **disagree** |
| depth at fixed ω₀ (0.1° sampling) | 1.1×10⁻⁴ / 1.4×10⁻⁵ | — | consistent with "≤10⁻⁴" only if spectrally resolved |
| focused (f/2) zero offset from plane-wave direction, 1c | +0.35° (ELI-NP: +0.33°) | not reported | new: 0.34% in ln r |
| 1c zero at ω₀ − 2σ / ω₀ + 2σ | +1.35° / −0.27° | not reported | the spectral tilt causes the filling |
| 1c focused \|dθ/d ln r\| | 102.14° | (93.6° plane wave) | consistent |
| 3c zero versus r | exists only for r ≲ 1.02 r_QED (χ₀ = 10.49°, 7.59°, 5.65°, 2.54° for c₁ × 0.97, 0.99, 1, 1.01) | not reported | the 3c zero sits near a fold and is strongly nonlinear |

**Reading of the comparison:**
- Geometry and plane-wave physics agree to all quoted digits.
- The 1c yields differ by +24–28% with a constant o/all ratio, i.e. an overall-normalization difference. Both codes have the same Gaussian-spectrum normalization in the paraxial limit. Probable sources are the sensitivity track's Monte-Carlo energy-δ treatment and its coarse ω₄ grid (7 points over ±0.2 eV). Arbitration (see reconciliation_beam.md): this code reproduces OPAL Table I to +2.7% (2153 vs 2097), and the gap is explained by the sensitivity track's k∥-based spectral weight.
- The depth disagreement is physical in our model. The zero is exact at each ω₄ but moves by about 0.4° per σ_ω, so a spectrally integrating detector sees about 1% filling. The information loss from this filling is small: in the planar case σ√N moves from 0.028 (resolved) to 0.0295 (integrated).

## 5. Candidate A: planar XFEL + two optical beams, total-yield null

**Re-derivation.** With our vertex in the geometry of Ahmadiniaz et al. PRD 108, 076005 (2023), Eqs. (A1)–(A3) (read in full), 2V = F_(A4) + O(ω_L/ω_x) with a = 4c₁ and b = 16c₂. The residual scales as 1/ω_x: 5×10⁻⁴, 5×10⁻⁵ and 5×10⁻⁶ at 10⁴, 10⁵ and 10⁶ eV, for l = 1 and l = 2.

Summing over both outgoing polarizations gives T = X² + Y² + 2XY cos(D + 2α_in), with X = 16(c₁ + c₂) cos Σ and Y = 16(c₁ − c₂). The minimum over α_in is (|X| − |Y|)², so the null **cos Σ₀ = |c₁ − c₂|/(c₁ + c₂) is confirmed**:
- exact vertex at 10 keV: Σ₀ = 74.176° (leading order 74.173°), N_min/N = 4×10⁻³¹, α_in = −D/2;
- Born–Infeld: Σ₀ = 90.000°;
- dΣ₀/d ln r = 27.56° (analytic and numeric). This is 3.6× less lever arm than candidate B.

**Focused** (crossed-beam scenario θ₁ = 0, θ₂ = π; XFEL 10 keV, 25 fs, 10¹² photons; optical 800 nm, 30 fs, 2×1.5 J; [scan_A.csv]({{artifact:35907586-6d35-4f88-a297-51b0515fde48}}), [scan_A2.csv]({{artifact:3642c6b7-bdbe-4b18-ae83-2e55073da8df}})):

| case | Σ₀ (°) | bias (°) | depth N_min/N_max | N_max per shot |
|---|---|---|---|---|
| w_L = 20λ, w_x = 3 µm (near plane-wave) | 74.173 | 0.000 | 3.8×10⁻⁷ | 2.6×10⁻⁶ |
| w_L = 2λ, w_x = 1 µm (base) | 74.013 | −0.161 | 2.6×10⁻⁴ | 9.7×10⁻⁴ |
| w_L = 4λ | 74.136 | −0.037 | 2.4×10⁻⁵ | 2.7×10⁻⁴ |
| w_x = 3 µm | 74.016 | −0.157 | 4.8×10⁻⁴ | 5.2×10⁻⁴ |
| 9 keV | 74.013 | −0.161 | 2.6×10⁻⁴ | 7.8×10⁻⁴ |
| c₁ × 1.01 | 74.288 | (+0.275 shift → 27.6°/ln r) | 2.5×10⁻⁴ | 9.7×10⁻⁴ |
| laser-1 delay 10 fs | 74.0126 | −0.0003 vs base | 2.6×10⁻⁴ | 7.8×10⁻⁴ |
| laser-1 offset 0.25 w_L out of plane | 74.0097 | −0.003 vs base | 1.2×10⁻³ | 8.8×10⁻⁴ |

The null survives well, with depth ≤10⁻³. But the yields of ≲10⁻³ photons/shot at HIBEF-class energies make it impractical. ReLaX delivers 3 J on target at 30 fs (Laso García et al., HPLSE 2021); EuXFEL/HED delivers ~10¹² photons at 5 keV. Candidate A is not recommended as a headline, in agreement with the sensitivity track.

## 6. Figures

![Fig. 1. Candidate B (planar, w₁₂ = 2λ, Θ₃ = 10°, 25 fs). (a) o-channel density at ω₀ versus (θ, β); the dashed line is the plane-wave zero 67.79°. (b) In-plane cuts: ω-integrated for w₁₂ = 2λ and 30λ, and at ω₀ for 2λ (minimum limited by the 0.2° sampling). (c) Zero angle versus signal frequency in units of the spectral σ_ω = 1/T.]({{artifact:4bfedac2-4bb3-444f-934c-71decedb7b6d}})

![Fig. 2. (a) Bias of the zero versus the waist of beams 1 and 2 (Θ₃ = 10°): exact vector beams versus transverse-only and IRL fields. (b) ω-integrated depth for each effect (o-channel; the last row is the i-leak without analyzer at η = 10⁻³). (c) Shift of the zero for each nuisance; red = shift produced by a 1% change of c₁/c₂. w = w₁₂ = 2λ = 1.6 µm.]({{artifact:d15c8b65-1971-45cc-a087-9bb86b18bbf3}})

## 7. Scripts
[b_core.py]({{artifact:b7e6727e-f2b0-4fa7-bf03-5b70c49c175a}}), [b_scan.py]({{artifact:45a15366-3f7f-4ad4-af5f-fea61f3708b7}}), [b_maps.py]({{artifact:2049d592-4101-439b-bfa8-e1b6f6155eeb}}), [b_fisher.py]({{artifact:90278791-0392-4ea4-b91c-68cae61ce0de}}), [a_core.py]({{artifact:085609d9-f264-47d9-80e4-032b5c7e1498}}), [a_scan.py]({{artifact:6e2e0d2e-71e5-4c33-8ff4-497a0825bae5}}), [a_scan2.py]({{artifact:c09bdf0e-a80e-4881-acba-0ca885b3c3fe}}), [opal_pw.py]({{artifact:f229d203-5daa-40fc-8280-55ee05ac2f1f}}), [opal_focus.py]({{artifact:ebcd0cd7-f14a-4257-bdb7-7e000db4e6ea}}), [opal_zero.py]({{artifact:29a40aa9-e5a1-49a7-8ed1-e0822b468c26}}), [opal_cut.py]({{artifact:cf3f32b8-28f8-45c5-91d7-106d81f3759f}}), [bench_beyond.py]({{artifact:995687ca-96b9-458c-813f-5a574d661ef9}}).

## 8. Not checked / limitations
- OPAL Table I and the yield discrepancy are now arbitrated in reconciliation_beam.md.
- The OPAL-cone Fisher information is now in reconciliation_beam.md.
- No shot-to-shot jitter Monte-Carlo ensemble: the jitter bias is inferred from deterministic offsets and their quadratic scaling.
- The n_out = 9 confirmation of the beyond-IRL benchmark-config numbers did not finish. Those numbers are on a coarse 1°×6° grid and for the probe-forward channel only, so they are **provisional**.
- No fine cut at w₁₂ = λ for figures.
- Candidate-A runs not done: w_L = λ, the grid-convergence pair, 12 keV, XFEL pointing, 10-PW-class energies.
- The arXiv:2503.04368 approach was not retrieved or used. The beyond-paraxial check uses exact vector angular-spectrum beams, which are a Maxwell solution but one specific polarization-apodization choice; the alternative B-projection was not run.
- Not modelled: real focal spots (Strehl, flat-top), chirp, pre-pulses, plasma, SASE spectral structure (the XFEL is transform-limited), derivative and two-loop corrections, and backgrounds other than the GKK Gaussian model.
- The planar candidate-B yields assume a hypothetical 3-way split of ELI-NP energy.
