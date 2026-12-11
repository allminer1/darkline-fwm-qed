# Beam-track reconciliation: OPAL Table I, yield normalization, OPAL-cone Fisher information

**Summary.**
1. This code reproduces OPAL Table I to +2.7% (2153 vs 2097 photons/shot).
2. The 24–28% one-colour yield gap with the sensitivity track is *not* a field-normalization or intensity-convention issue. It comes from that track's spectral weight, which is written in k∥ rather than |k|. Switching this code to the k∥ convention lowers the dark-line yield by 25% (2.78 → 2.08), which spans the gap.
3. On the OPAL cone, with an o-analyzer and the focusing bias modelled, σ(ln r)·√N is:
   - one-colour: 0.045 ω-integrated, 0.043 spectrally resolved;
   - three-colour: 0.048 ω-integrated, 0.044 spectrally resolved.

   A 5% waist uncertainty, or a free waist, changes these by ≤4%.
4. The OPAL 1c focused dθ/d ln r is corrected to **102.14°**.

Data: `reconciliation_beam.csv`; scripts `opal_table1.py`, `opal_fisher_maps.py`, `opal_fisher.py`, `specpar_test.py`; maps `opal_fisher_maps.npz`; full table `opal_fisher.csv`.

## 1. OPAL Table I with this engine

Source: Rinderknecht et al., arXiv:2503.21856 / doi 10.1063/5.0272791, Sec. III and Table I (read).
- Beams L1 and L2 at (θ, ϕ) = (90°, ±71.5°) and L3 at (18.5°, 0°); polarizations 315°, 135° and 45°.
- OPAL's polarization convention, Eqs. (14)–(15): Ê = cos ξ ê₁ + sin ξ ê₂, with ê₁ ∝ (ẑ×k)×k and ê₂ ∝ ẑ×k.
- 0.9 µm, 20 fs FWHM, beam FWHM 1.349 µm (w₀ = 1.1457 µm, f/2), energies 119.7/119.7/266 J.
- Signal integrated over all polarizations within 30° of k̂₄.

| quantity | this code (vector beams) | this code (transverse-only fields) | OPAL | sensitivity track |
|---|---|---|---|---|
| photons/shot | **2153** (+2.7%) | 2212 (+5.5%) | 2097 | 1992 (−5.0%) |
| energy ± rms (eV) | 1.380 ± 0.064 | 1.380 ± 0.064 | 1.383 ± 0.064 | 1.41 ± 0.071 |
| angle containing 50% / 90% | 11.2° / 21.2° (2.5° grid) | 11.2° / 21.2° | 9.8° / 19.4° | — |

**Emission formula.** OPAL Eq. (11), dE/dωdΩ = ω⁴/(16π³)|n×[M̃ + n×P̃]|², is algebraically identical to our dN = d³k/(2π)³ |S|² with S = √(ω/2)[ε*·P̃ + (k̂×ε*)·M̃]. Their P and M, Eqs. (9)–(10), equal ∂L/∂E and ∂L/∂B of their Eq. (7), which is our Lagrangian with c₁ = α²/90m⁴ and c₂ = 7α²/360m⁴.

**Intensity convention.** Fields are fixed by the exact pulse energy. They give a cycle-averaged peak intensity I = cε₀E₀²/2 of 2.73×10²³ W/cm² (L1) and 6.06×10²³ W/cm² (L3); with the E₀² convention these are 5.45×10²³ and 1.212×10²⁴.
- OPAL lists 1.21×10²⁴ for L3, so **OPAL's "peak intensity" is the instantaneous peak cε₀E₀², not the cycle average.**
- OPAL's L1/L2 entries (4.85×10²³ = 0.89 × E₀²) reflect its stated 0.9 masking factor.
- The sensitivity track derives E₀ from the pulse energy with I = E₀²/2 (its `I_from_beam`, `E0_from_I`), which is identical to our energy normalization; the field amplitudes in the two codes therefore agree.
- **The energy-based normalization is the right one.** It is self-consistent with the tabulated energies and reproduces OPAL's own L3 intensity under OPAL's convention. Using the tabulated intensity as a cycle average instead would overstate E₀² by 2× and the yield by 8×.

## 2. Origin of the dark-line yield gap

The sensitivity track's Monte-Carlo amplitude weights each plane-wave component with exp(−k⊥²w²/4 − (k∥ − ω)²T²/4), with k∥ = k·n̂, while enforcing exact on-shell energy conservation. Our angular spectrum uses exp(−k⊥²w²/4 − (|k| − ω)²T²/4).
- For an off-axis component of the same frequency, k∥ = √(Ω² − k⊥²) ≈ Ω − k⊥²/2Ω. The k∥ form therefore shifts off-axis components spectrally and suppresses them.
- Running our engine in the dark-line 1c configuration (15×15 grid, o-channel) with the k∥ weight gives N_o = 2.078, against 2.782 with the |k| weight, a 25% reduction. This alone accounts for the 24–28% gap (2.23 sensitivity track versus 2.76 here). The residual ≈7% matches the 8% inter-code spread already seen on Table I, attributable to Monte-Carlo sampling, the Gaussian-smeared energy δ and the coarse ω grid.
- **Why the gap is larger in the dark-line configuration than in Table I:** the dark line puts a zero on the beam-3 axis, so the signal comes from off-axis (θ ≈ 5–15°) components of beam 3. Those are exactly the ones the k∥ weight suppresses.
- **The |k| form is the correct one.** It is the angular-frequency decomposition of a paraxial Gaussian beam with a Gaussian temporal envelope: weight in frequency Ω = |k| and in k⊥. This is the field model OPAL integrates in space-time, and it is the form our Table I agreement (+2.7%) validates.

**Recommendation.** Use this code's yields: OPAL 1c N_o = 2.76/shot, ELI-NP 1c 2.21, OPAL 3c 2.24.

## 3. OPAL-cone Fisher information (this code)

Setup:
- Complex amplitude maps S = c₂(r S₁₀ + S₀₁) on a 25×25 tan grid within 30° (2.5° bins) × 11 ω₄ bins.
- o-analyzer; normalization K profiled; Poisson statistics; no background; ideal detection.
- "Bias modelled": the forward model is the focused model, so the +0.35° (1c) focusing shift and the spectral tilt are included and not free.
- Nuisance variant: common waist scale of all three beams, ±5% finite difference, with a 5% Gaussian prior or left free.

| variant | detection | nuisance | N_o/shot | σ(ln r)·√N | σ(ln r)/shot | waist constrained to |
|---|---|---|---|---|---|---|
| 1c | ω-integrated | none (bias modelled) | 2.62 | **0.0449** | 0.0277 | — |
| 1c | ω-integrated | waist, 5% prior | 2.62 | 0.0449 | 0.0277 | 4.9% |
| 1c | ω-integrated | waist, free | 2.62 | 0.0449 | 0.0278 | 31% |
| 1c | spectrally resolved | none | 2.62 | **0.0432** | 0.0267 | — |
| 1c | spectrally resolved | waist, 5% prior | 2.62 | 0.0432 | 0.0267 | 4.9% |
| 3c | ω-integrated | none | 2.24 | **0.0482** | 0.0322 | — |
| 3c | ω-integrated | waist, 5% prior | 2.24 | 0.0482 | 0.0323 | 4.9% |
| 3c | ω-integrated | waist, free | 2.24 | 0.0495 | 0.0331 | 24% |
| 3c | spectrally resolved | none | 2.24 | **0.0437** | 0.0292 | — |
| 3c | spectrally resolved | waist, 5% prior | 2.24 | 0.0438 | 0.0293 | 4.9% |

- **Comparison with the sensitivity track** (o-analyzer, perfect resolution: 0.045 for 1c, 0.055 for 3c): 1c agrees; 3c is 12% better here.
- **Effect of the ~1% spectral filling:** it costs only 4% (1c) and 10% (3c) of the information, because the information comes mostly from the asymmetry across the cone.
- **Waist systematic:** the waist barely degrades the per-shot precision, since the data separate the waist (envelope width) from r (zero position). With a 5% external prior the waist still sets a systematic floor of about 3–4×10⁻⁴ in ln r. That estimate is from the planar dθ/dw (3.8×10⁻⁴ per 5%); a dedicated cone value was not computed. The floor matters only once σ_stat ≲ 10⁻³.
- **3c caveat:** the 3c zero sits near a fold (it disappears for r ≳ 1.02 r_QED), so its Fisher number is local and assumes r near the QED value.

## 4. Correction

The OPAL 1c focused d(zero)/d ln r from `opal_zero.json` v_roots is (1.36252 − (−0.68039))/ln(1.01/0.99) = **102.14°**. The 102.2° in the previous report was a hand-transcribed value, not read from code output; dividing by ln(1.01/0.99) or by its rounded value 0.0200 gives 102.14° either way. It is corrected in `opal_cone_crosscheck.csv` and `beam_results.md` (new versions).

## Not checked
- Angular bins are 2.5°; the sensitivity track used about 1.6°. Not refined.
- No detection efficiency, background or jitter in these Fisher numbers.
- The waist nuisance varies a common scale of all three beams; separate waists were not varied.
- The k∥-weight test used a coarser 15×15 grid. Its ratio (0.747) is grid-consistent with the 25×25 yields (2.782 vs 2.76) but not re-run at 25×25.
