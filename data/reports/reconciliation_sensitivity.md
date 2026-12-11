# Reconciliation of the sensitivity track with the independent beam-simulation code

Inputs: the beam code's `beam_results.md` and `opal_cone_crosscheck.csv`, and this track's amplitude maps (`darkline_maps.npz`; 7 ω₄ bins, vector angular-spectrum Monte Carlo). Output tables: `reconciliation_tables.csv` (shots needed) and `reconciliation_bsm.csv` (BSM bounds).

## (a) Spectral tilt of the dark line and its ω-integrated depth

**The beam code is right; my earlier depth statement was wrong.** The "≤10⁻⁴" quoted in `sensitivity_report.md` §3 was the *global* minimum of the map, which sits in a low-signal corner. It was not the depth across the line. Measured properly (row-wise min/max across the line, median of the central rows), my maps give:

| quantity | this model | beam code |
|---|---|---|
| 1c ω-integrated o-depth | 1.0×10⁻² | 1.36×10⁻² |
| 1c depth at the ω₀ bin | 4.3×10⁻³ (limited by 2.3° pixels and MC noise) | 1.1×10⁻⁴ (0.1° sampling) |
| 1c zero position versus ω₄ (central row) | u = +2.24°, +1.22°, +0.38° at ω₀ − 1σ, ω₀, ω₀ + 1σ (lab u-angle; du/d ln r = 170°) | +1.35° / −0.27° at ω₀ ∓ 2σ (dθ/d ln r = 102°) |
| tilt in ln-r units | ≈ 0.58% per σ_ω (0.99° u per σ_ω) | ≈ 0.40% per σ_ω (0.40° per σ_ω) |

Both models show the same effect with the same sign: the zero moves to smaller angle as ω₄ rises. They agree to within this model's Monte Carlo noise. My 3c maps are too noisy along the line direction to quote a tilt, so I adopt the beam code's 3c depth of 9.5×10⁻³.

**Impact on the earlier numbers.** The Fisher numbers and shot counts in `sensitivity_report.md` were *already* computed with ω-integrated detection. They summed |A|² incoherently over the ω₄ bins, so the tilt-induced filling is included, and they used the full model as the fit template. They therefore stand as the "ω-integrated" case. Only the prose depth claim is withdrawn.

**Spectrally resolved detection** (ω₄ bins as separate channels; B = 0, 1° resolution), σ(ln r)·√N:

| variant | ω-integrated | spectrally resolved |
|---|---|---|
| 1c | 0.047 | 0.046 |
| 3c | 0.061 | 0.052 |

The gain grows with background, because the background is spread over all bins while the line stays dark within each bin. With B1, spectral resolution saves about 40% of the 1% shots for 1c and about 25% for 3c (tables below).

## (b) Deterministic focusing bias

My model is also a vector-beam model: every plane-wave component carries its own transverse polarization. It does show the bias. The ω-integrated zero at the signal axis is offset by u = +1.0°, equivalent to **+0.59% in ln r**; the beam code finds **+0.35°, or 0.34% in ln r**. The sign agrees, and the size agrees within a factor of 1.7, consistent with my coarser grid and MC noise.

In my analysis the template *is* the focused model, so the bias is absorbed. That makes it a **model-dependence systematic**, not a statistical one. Two scenarios:
- **Bias modelled** with the beam code: the residual is 3.8×10⁻⁴ in ln r, from the beam code's 5% waist uncertainty.
- **Bias unmodelled**, i.e. the fit uses the plane-wave line position: a 0.34% offset adds to the floor. The 3c value is not reported by the beam code, so the 1c value is assumed.

Combined floors are 0.570% (modelled) or 0.663% (unmodelled), together with the 0.569% jitter floor (0.3 µm / 5 fs).

## (c) Yields

The beam code's 1c yields are ×1.24 (OPAL) and ×1.28 (ELI-NP) of mine. For 3c (o-analyzer) the factor is ×0.95; the ELI-NP 3c case was not run, so the OPAL ratio is used. Both yield sets are tabulated.

## Recomputed headline table

Conditions: B1 background (gated, ~20/shot before analyzer), 0.3 µm / 5 fs jitter floor, focusing bias modelled, η = 0.43 (1c) / 0.36 (3c), K̄ = 0.63, 1° resolution, Monte Carlo factor 1.15. A minimum of 20 signal photons applies (200 if B ≥ S).

| Facility | Var. | Yields | Detection | S_det/shot | σ(ln r)/shot | Shots 10% | Shots 1% | Hours 1% |
|---|---|---|---|---|---|---|---|---|
| OPAL | 3c | this model | ω-integrated | 0.535 | 0.096 | 37 | 137 | 11.4 |
| OPAL | 3c | this model | spectrally resolved | 0.535 | 0.083 | 37 | 102 | 8.5 |
| OPAL | 3c | beam code | ω-integrated / resolved | 0.507 | 0.099 / 0.085 | 39 | 145 / 108 | 12.1 / 9.0 |
| OPAL | 1c | this model | ω-int. / resolved | 0.606 | 0.225 / 0.171 | 330 | 749 / 434 | 62 / 36 |
| OPAL | 1c | beam code | ω-int. / resolved | 0.750 | 0.184 / 0.142 | 267 | 504 / 299 | 42 / 25 |
| ELI-NP | 3c | this model | ω-integrated | 0.446 | 0.106 | 45 | 165 | 2.75 |
| ELI-NP | 3c | this model | spectrally resolved | 0.446 | 0.091 | 45 | 123 | 2.05 |
| ELI-NP | 3c | beam code | ω-int. / resolved | 0.422 | 0.109 / 0.094 | 47 | 174 / 130 | 2.9 / 2.2 |
| ELI-NP | 1c | this model | ω-int. / resolved | 0.470 | 0.286 / 0.215 | 425 | 1210 / 684 | 20 / 11 |
| ELI-NP | 1c | beam code | ω-int. / resolved | 0.601 | 0.226 / 0.172 | 333 | 760 / 440 | 12.7 / 7.3 |

The 10% column is set by the 20/200-photon minimum and is therefore the same for both detection modes.

**Focusing bias unmodelled** (shots for 1%): ELI-NP 3c 199 (ω-integrated) / 148 (resolved); OPAL 3c 165 / 123; ELI-NP 1c 1460 / 823; OPAL 1c 902 / 523.

**Two-loop 3σ test** (σ = 0.059%): impossible in every case because the 0.57% jitter floor dominates. Statistically it would need ~3×10⁴ ELI-NP 3c shots.

## BSM numbers (95% CL; three-colour; √s = 5.13 eV)

| Case | σ(ln r) | M_BI (MeV) | g_aγγ at 1 eV (GeV⁻¹) | g/m heavy (eV⁻²) |
|---|---|---|---|---|
| ELI-NP 1000 shots, ω-int., floors, bias modelled | 0.661% | 18.5 | 1.01×10⁻⁵ | 2.5×10⁻¹⁵ |
| same, spectrally resolved | 0.639% | 18.6 | 0.99×10⁻⁵ | 2.5×10⁻¹⁵ |
| same, bias unmodelled (ω-int. / resolved) | 0.742% / 0.723% | 17.9 / 18.0 | 1.07×10⁻⁵ / 1.05×10⁻⁵ | 2.7×10⁻¹⁵ |
| OPAL 3000 shots, stat only (ω-int. / resolved) | 0.176% / 0.152% | 25.8 / 26.8 | 5.2×10⁻⁶ / 4.8×10⁻⁶ | 1.3×10⁻¹⁵ / 1.2×10⁻¹⁵ |
| OPAL 3000 shots, with floors (bias modelled / unmodelled) | 0.597% / 0.686% | 19.0 / 18.3 | 9.6×10⁻⁶ / 1.03×10⁻⁵ | 2.4×10⁻¹⁵ / 2.6×10⁻¹⁵ |

## Do the conclusions change?

**No change to the verdict (CONDITIONAL); there are three corrections.**
1. The dark line is a *shifted, spectrally tilted* zero. A spectrally unresolved detector sees it filled to ~1% of peak, not ≤10⁻⁴. The information loss from this is already in the published shot numbers. Spectral resolution recovers 25–40% of the 1% shots. "Spectrally resolved detection (or ω₄-modelling)" and "a vector-beam forward model as fit template" become explicit conditions.
2. The focusing bias (0.34% in ln r, beam code; 0.59% in this model) must be modelled. If it is not, the 1% shot counts rise by about 20% (3c), which is still feasible. It is irrelevant next to the jitter floor for the two-loop target, which stays out of reach.
3. With the beam code's yields, 1c needs about 35% fewer shots and 3c about 5% more. The headline best case (ELI-NP 3c, 1% in 123–210 shots, 2–3.5 h) is robust to all three effects. BSM bounds move by less than 5% and remain non-competitive.

## Not checked

- 3c tilt and focusing bias in this model: the Monte Carlo noise along the line is too large, so beam-code values are used.
- An ELI-NP 3c beam-code yield: the OPAL 3c ratio is applied instead.
- Finer ω₄ binning: 7 bins were used, so the spectrally resolved gain is a lower bound.
- The spectral distribution of the background: assumed flat across ω₄ bins.
