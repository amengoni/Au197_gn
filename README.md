# 197Au(γ,n)196Au — photon-induced 196Au in the BurialDating Au foils

Estimate of the 196Au activity produced in a gold activation foil by the prompt
in-beam photon flux at n_TOF EAR1 through 197Au(γ,n)196Au, and of the
corresponding counts in the 196Au γ lines (355.73 keV and 333.03 keV). The
result is compared with the measured counts. What is left over belongs to
197Au(n,2n)196Au.

## Folder layout

```
197Au_gn/
├── README.md                       this file
├── input_EAR1CC_BurialDating       sample, γ-line and irradiation data (16 columns)
├── CGuerrero-2013.pdf              C. Guerrero et al., Eur. Phys. J. A 49 (2013) 27
├── plot_xsect                      gnuplot macro for the cross section (see note below)
├── data/
│   ├── 197Au.gn                    TENDL-2025 197Au(γ,n)196Au, E [MeV], σ [b] (ZVView copy)
│   ├── EAR1-gflux                  prompt photon flux, 10 bins/decade (see "Flux units")
│   ├── figure_15_prompt_photon_flux_data.txt   digitized points of Fig. 15
│   └── EAR1-gflux-fig15vec         (optional) Fig. 15 extracted from the PDF vector graphics, 100 bins/decade
├── scripts/
│   ├── calculate_gn_activity.py    (γ,n) activity and γ-line counts   <-- main script
│   ├── binnerize.py, rebinnerize.py           rebinning helpers (STDIN driven)
│   └── calculate_counts.py, calculate_sacs.py, calculate_ms3.py   neutron-activation chain
└── results_gn/                     results of the runs listed below
```

## Requirements

Python 3 with `numpy` (≥ 1.25, for `numpy.trapezoid`). Nothing else.

## Quick start

Run all commands from the root folder `197Au_gn/`, because the default paths
(`data/...`) are relative to it.

```bash
cd /Users/amengoni/cernbox/research/ntof/BurialDating/197Au_gn

# 1. Default: user flux file data/EAR1-gflux, TENDL-2025 cross section, BIF from the input file
python3 scripts/calculate_gn_activity.py input_EAR1CC_BurialDating

# 2. Digitized Fig. 15 points (pointwise, log-log interpolated; column 2 = Prompt H2O)
python3 scripts/calculate_gn_activity.py input_EAR1CC_BurialDating \
        --flux data/figure_15_prompt_photon_flux_data.txt --flux-col 2

# 3. Fig. 15 histogram extracted from the PDF vector graphics (100 bins/decade)
python3 scripts/calculate_gn_activity.py input_EAR1CC_BurialDating --flux data/EAR1-gflux-fig15vec

# Help
python3 scripts/calculate_gn_activity.py -h
```

Case 3 needs `data/EAR1-gflux-fig15vec`. If it is not there, copy it into
`data/` first (it is available as a separate file).

To keep the output, redirect it (this is how the files in `results_gn/` were made):

```bash
python3 scripts/calculate_gn_activity.py input_EAR1CC_BurialDating \
        --table results_gn/tab_gflux.txt > results_gn/out_gflux.txt
```

## Options

| option | default | meaning |
|---|---|---|
| `input` (positional) | — | 16-column BurialDating input file. Only rows with line 21 or 22 (196Au) are used, and geometry and times are taken from them. |
| `--flux FILE` | `data/EAR1-gflux` | Photon lethargy flux E·dΦ/dE, energies in MeV, per pulse of `--ppp` protons, integrated over the beam profile. With 3 columns (`Elow Eup value`) it is read as a binned flux. With ≥ 2 columns plus `--flux-col` it is read as pointwise. |
| `--flux-col N` | none | 1-based column of E·dΦ/dE. Setting it forces pointwise mode (log-log interpolation). |
| `--xs FILE` | `data/197Au.gn` | σ(γ,n): E [MeV], σ [b], interpolated lin-lin. The integral starts at the threshold point (8.072 MeV for TENDL-2025). |
| `--bif X` | BIF of the 196Au rows (0.766) | Photon beam interception factor. |
| `--mu-rho X` | 0.050 cm²/g | Au mass attenuation coefficient for the thin-target photon attenuation (1−e^(−μt))/(μt). Use 0 to switch it off. |
| `--ppp X` | 7e12 | Protons per pulse of the flux normalisation. |
| `--table FILE` | none | Writes the per-bin contributions to ∫σ·E dΦ/dE d(ln E). |

## Flux units (important)

Fig. 15 of Guerrero et al. (2013) gives the photon flux as **E·dΦ/dE per pulse**,
where a pulse is the nominal 7×10¹² protons, and the flux is **integrated over the
full spatial beam profile**. This is a lethargy flux, in the same convention as the
evaluated neutron flux ("beam" units of `calculate_counts.py`).

`data/EAR1-gflux` is the digitized Fig. 15 prompt curve averaged per bin with
`binnerize.py` (`linear` interpolation, `density` normalisation, 10 bins/decade,
energies in MeV). Each value is therefore ⟨E·dΦ/dE⟩ in the bin. It is **not** the
number of photons in the bin and **not** dΦ/dE. The number of photons in bin i is
φᵢ·ln(Eup/Elow). The file is reproduced exactly by

```bash
printf "data/figure_15_prompt_photon_flux_data.txt\n3 1 2\n0.01 1000 1 10 linear density\n" \
    | python3 scripts/binnerize.py          # writes ./out_binned
```

## Formulas used by calculate_gn_activity.py

```
n_areal   = (m / M_Au · N_A) / (π r²)                        [atoms/cm²]
Y_pulse   = BIF · f_att · n_areal · Σ_i φ_i ∫_{Elow,i}^{Eup,i} σ(E)/E dE · 1e-24     [196Au / pulse]
N_pulses  = N_protons / 7e12
R         = Y_pulse · N_pulses / t_irr                        [196Au / s, constant beam assumed]
A0        = R · (1 − exp(−λ t_irr))                           [Bq, end of irradiation]
C_γ       = A0/λ · exp(−λ t_wait) · (1 − exp(−λ t_count)) · ε · I_γ
```

λ uses T½(196Au) = 532790.4 s (6.1665 d), the same value as in `calculate_counts.py`.
The activation part follows the same conventions as `calculate_counts.py`.

## Results for input_EAR1CC_BurialDating (BIF = 0.766)

| flux | 196Au / pulse | A0 [Bq] | C(355.7 keV) / measured | C(333.0 keV) / measured |
|---|---|---|---|---|
| `data/EAR1-gflux` | 10.49 | 1.849 | 3337 / 9226 = 0.362 | 920.5 / 2625 = 0.351 |
| digitized points, log-log | 9.88 | 1.742 | 3142 / 9226 = 0.341 | 866.8 / 2625 = 0.330 |
| Fig. 15 vector extraction | 9.72 | 1.713 | 3091 / 9226 = 0.335 | 852.6 / 2625 = 0.325 |

(γ,n) accounts for about one third of the measured 196Au, and 90% of the yield comes
from photons of 10–20 MeV. Details: `results_gn/au196_gn_results.md`,
`results_gn/out_*.txt` and the figure `results_gn/au196_gn_flux_xs.png`.

Main caveats:
- **BIF:** the photon BIF is assumed equal to the high-energy neutron BIF. Results scale linearly with it; BIF = 0.455 gives 0.594×.
- **Target generation:** Fig. 15 is a simulation for the 2nd-generation spallation target.
- **Cross section:** the TENDL-2025 σ(γ,n) uncertainty is roughly 5–10% near the GDR peak.
- **Delayed photons:** they are neglected (≈10⁻³ of the prompt flux above 8 MeV).

## Other scripts

- `binnerize.py` and `rebinnerize.py` read their configuration from STDIN; run either one without input or with `-h` for the line-by-line format.
- `calculate_counts.py`, `calculate_sacs.py` and `calculate_ms3.py` belong to the neutron-activation chain: (n,γ), (n,2n), (n,4n), SACS and the multiple-scattering Monte Carlo. They need files that are **not** in this folder: `data/Au197.ng`, `Au197.n2n`, `Au197.n4n`, `Au197.ntot`, `element_properties.dat` and the neutron spectrum files. Run them from the full BurialDating setup, for example:
  ```bash
  python3 scripts/calculate_counts.py input_EAR1CC_BurialDating beam 200 1
  ```

## Note on plot_xsect

`plot_xsect` plots `"197Au.ng"`, but the cross section file is `data/197Au.gn`.
To use it from the root folder, change the plot line to
`plot "data/197Au.gn" u 1:2 w steps lw 2` and run `gnuplot -p plot_xsect`.
