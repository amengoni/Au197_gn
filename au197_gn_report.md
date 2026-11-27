
# 196Au production by 197Au(γ,n) in the EAR1CC Au foil — short report

## 1. Purpose
The 196Au measured in the EAR1CC gold foil (input_EAR1CC_BurialDating) is usually attributed to 197Au(n,2n)196Au. The prompt in-beam photon flux at n_TOF EAR1 also extends well above the 197Au(γ,n) threshold (8.07 MeV). This calculation estimates the 196Au made by photons, i.e. the part of the measured 196Au that does not come from (n,2n).

## 2. Inputs
| quantity | value |
|---|---|
| sample | Au foil, m = 1.3080 g, Ø 30 mm, t = 0.0958 mm → 5.658e20 at/cm² (0.185 g/cm²), 3.999e21 atoms |
| beam | 2.630e18 protons = 3.757e5 nominal pulses of 7e12 p |
| times | t_irr = 1 965 745 s, t_wait = 15 725 s, t_count = 259 889 s |
| photon flux | prompt in-beam γ, E·dΦ/dE per 7e12-p pulse, integrated over the beam profile (capture collimator); Guerrero et al., EPJA 49 (2013) 27, Fig. 15 ([data/CGuerrero-2013.pdf](data/CGuerrero-2013.pdf)) |
| cross section | TENDL-2025 197Au(γ,n)196Au; threshold 8.072 MeV, maximum 498 mb at 13 MeV (GDR) |
| BIF (photons) | 0.766, taken equal to the BIF of the 196Au (high-energy neutron) rows |
| photon attenuation | 0.9954 (thin target, μ/ρ = 0.050 cm²/g) |
| decay data | T½(196Au) = 6.1665 d; 355.73 keV (I = 0.870, ε = 9.599e-3), 333.03 keV (I = 0.229, ε = 1.006e-2) |

## 3. Method
Same activation conventions as calculate_counts.py (script: scripts/calculate_gn_activity.py):

```
Y_pulse = BIF · f_att · n_areal · Σ_i φ_i ∫ σ(E)/E dE · 1e-24        [196Au / pulse]
R       = Y_pulse · N_pulses / t_irr                                 (constant beam)
A0      = R · (1 − e^(−λ t_irr))
C_γ     = A0/λ · e^(−λ t_wait) · (1 − e^(−λ t_count)) · ε · I_γ
```
φ_i is the lethargy flux E·dΦ/dE. The σ integral starts at the zero-σ threshold point (8.072 MeV), so the ramp up to 9 MeV is included. Three representations of the same Fig. 15 prompt curve were used to check the sensitivity to digitisation and binning.

## 4. Results

Reference case (data/EAR1-gflux, 10 bins/decade):
- photons above threshold: 2.06e5 per pulse (full beam); flux-averaged σ above threshold = 118 mb
- ∫σ·E dΦ/dE dlnE = 2.43e4 b·γ/pulse → 10.49 196Au per pulse, 3.94e6 196Au in total
- R = 2.00 s⁻¹, saturation factor 0.922, A0 = 1.85 Bq at end of irradiation (1.41 Bq/g), 1.81 Bq at start of counting

| flux representation | 196Au / pulse | A0 [Bq] | C(355.7 keV) | C/C_exp | C(333.0 keV) | C/C_exp |
|---|---|---|---|---|---|---|
| data/EAR1-gflux (10 bins/dec) | 10.49 | 1.849 | 3337 | 0.362 | 920.5 | 0.351 |
| digitised points, log-log interp. | 9.88 | 1.742 | 3142 | 0.341 | 866.8 | 0.330 |
| Fig. 15 vector extraction (100 bins/dec) | 9.72 | 1.713 | 3091 | 0.335 | 852.6 | 0.325 |

Measured: 9226 counts (355.73 keV) and 2625 counts (333.03 keV).

The two γ lines give consistent ratios (within 3%). The three flux representations agree within 8%. The coarse 10 bins/decade file gives the highest value: in the 8–20 MeV region its bin averages lie a few percent above the finer representations (Figure 1, top). The vector extraction (100 bins/decade) is the most faithful representation of Fig. 15.

About 90% of the (γ,n) yield comes from photons of 10–20 MeV (Figure 1), i.e. from the GDR region.

![Figure 1](results_gn/au196_gn_flux_xs.png)

**Figure 1.** Top: prompt photon flux (three representations of Guerrero 2013 Fig. 15) and the TENDL-2025 197Au(γ,n) cross section. Bottom: σ·E dΦ/dE, the yield per unit ln E.

## 5. Uncertainties and caveats
1. **Photon BIF.** The largest single assumption. The photon beam profile is taken to be the same as the high-energy neutron one (BIF = 0.766). All results scale linearly with the BIF; BIF = 0.455 (the low-energy value) would give C/C_exp ≈ 0.20–0.21.
2. **Photon flux.** Fig. 15 is a simulation for the 2nd-generation spallation target with H2O moderator. No measured photon spectrum above 8 MeV is available; the spectrum of the target used in the irradiation may differ.
3. **Cross section.** TENDL-2025 σ(γ,n); about 5–10% uncertainty near the GDR peak.
4. **Delayed photons** are neglected; above 8 MeV they are about 10⁻³ of the prompt component.
5. **Time structure.** The prompt photons arrive within the first ~0.5 µs (γ-flash); this does not affect an activation yield integrated over the irradiation. A constant beam intensity is assumed for the saturation factor (0.922); with T½ = 6.17 d and t_irr ≈ 22.8 d, an uneven proton history could change A0 by a few percent.

## 6. Conclusion
The prompt in-beam photon flux produces, through 197Au(γ,n), about **one third (0.33–0.36)** of the 196Au measured in the EAR1CC Au foil, i.e. A0 ≈ 1.7–1.8 Bq at end of irradiation. The remaining ≈ 64–67% (≈ 5900–6100 counts in the 355.7 keV line) is to be attributed to 197Au(n,2n)196Au. The (γ,n) correction is therefore not negligible for the (n,2n) analysis. Its uncertainty is dominated by the photon BIF and by the simulated photon spectrum, rather than by the digitisation of Fig. 15.

## Files (paths relative to this report)
- [scripts/calculate_gn_activity.py](scripts/calculate_gn_activity.py) — calculation; [README.md](README.md) — usage, options, units
- [input_EAR1CC_BurialDating](input_EAR1CC_BurialDating) — sample, γ-line and irradiation data
- [data/197Au.gn](data/197Au.gn) — TENDL-2025 σ(γ,n), plotted in [197Au(g,n)196Au_xsection.pdf](197Au(g,n)196Au_xsection.pdf) with [plot_xsect](plot_xsect)
- [data/EAR1-gflux](data/EAR1-gflux), [data/figure_15_prompt_photon_flux_data.txt](data/figure_15_prompt_photon_flux_data.txt) — prompt photon flux (binned, digitised points)
- [results_gn/out_gflux.txt](results_gn/out_gflux.txt), [out_points.txt](results_gn/out_points.txt), [out_vec.txt](results_gn/out_vec.txt) — full outputs of the three runs
- [results_gn/tab_gflux.txt](results_gn/tab_gflux.txt), [tab_vec.txt](results_gn/tab_vec.txt) — per-bin contributions to the σ integral
- [results_gn/au196_gn_results.md](results_gn/au196_gn_results.md) — results table; [results_gn/au196_gn_flux_xs.png](results_gn/au196_gn_flux_xs.png) — Figure 1
