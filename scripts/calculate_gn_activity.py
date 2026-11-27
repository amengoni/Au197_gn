#!/usr/bin/env python3
"""
calculate_gn_activity.py -- 196Au activity and gamma-line counts from 197Au(g,n)196Au
                            induced by the in-beam photon flux at n_TOF.

Physics
-------
  Photon flux (Guerrero et al., EPJA 49 (2013) 27, Fig. 15) is a LETHARGY flux
      phi_L(E) = E dPhi/dE   [photons / pulse of 7e12 p, integrated over the full beam profile]
  so the reaction yield per pulse in the sample is
      Y_pulse = BIF * n_areal * Int sigma(E) phi_L(E) dlnE ,   n_areal = N_atoms / (pi r^2)
  ( = BIF * n_areal * Int sigma(E) dPhi/dE dE ).  For a binned flux file (constant E dPhi/dE
  in each bin) this is  sum_i phi_L,i * Int_{Elow,i}^{Eup,i} sigma(E)/E dE.
  A thin-target photon attenuation factor f_att = (1 - exp(-mu t)) / (mu t) is applied.

  Activation (same convention as calculate_counts.py: constant beam over t_irr):
      R      = Y_pulse * (N_protons / 7e12) / t_irr          [196Au atoms / s]
      A0     = R * (1 - exp(-lambda t_irr))                  [Bq at end of irradiation]
      C_gam  = A0/lambda * exp(-lambda t_wait) * (1 - exp(-lambda t_count)) * eps * I_gam

Input
-----
  input file   : 16-column BurialDating input (e.g. input_EAR1CC_BurialDating); rows with
                 line 21/22 (196Au) are used for counts; geometry/times are taken from them.
  flux file    : 3 columns  Elow Eup EdPhi/dE  -> binned lethargy flux   (e.g. data/EAR1-gflux)
                 >=2 columns E EdPhi/dE [...]   -> pointwise lethargy flux, log-log interpolated
                 Energies in MeV.
  xs file      : 2 columns E[MeV] sigma[b] (ZVView/TENDL copy, '#' comments), lin-lin interpolated.

Usage
-----
  python3 scripts/calculate_gn_activity.py input_EAR1CC_BurialDating
  python3 scripts/calculate_gn_activity.py input_EAR1CC_BurialDating --flux data/EAR1-gflux
  python3 scripts/calculate_gn_activity.py input_EAR1CC_BurialDating \
          --flux data/figure_15_prompt_photon_flux_data.txt --flux-col 2 --bif 0.766
"""
import argparse
import sys
import numpy as np

NA = 6.02214076e23
M_AU = 196.966569             # g/mol
T_HALF_196AU = 532790.4       # s (6.1665 d), same value as calculate_counts.py
PROTONS_PER_PULSE = 7.0e12    # nominal n_TOF pulse of Guerrero et al. (2013)
MU_RHO_AU = 0.050             # cm2/g, approx. Au mass attenuation at 10-20 MeV (NIST XCOM ~0.046-0.057)
LINES_196AU = ("21", "22")


def load_columns(fname):
    rows = []
    with open(fname) as f:
        for ln in f:
            s = ln.split("#", 1)[0].strip()
            if s:
                rows.append([float(t) for t in s.split()])
    return np.array(rows)


def load_xs(fname):
    d = load_columns(fname)
    e, s = d[:, 0], d[:, 1]
    # ZVView copies may contain repeated abscissae (e.g. 30 MeV twice): keep order, make strictly increasing
    e = e + np.arange(len(e)) * 1e-12
    return e, s


def sigma_at(e, exs, sxs):
    return np.interp(e, exs, sxs, left=0.0, right=0.0)


def yield_integral(flux_file, flux_col, exs, sxs, npts=200):
    """Return Int sigma(E) phi_L(E) dlnE  [barn * photons / pulse] and a per-bin table."""
    d = load_columns(flux_file)
    nz = np.nonzero(sxs)[0]
    lo = exs[max(nz[0] - 1, 0)]                     # threshold point (sigma = 0) before the first non-zero value
    hi = exs[min(nz[-1] + 1, len(exs) - 1)]         # end point after the last non-zero value
    if d.shape[1] == 3 and flux_col is None:                 # binned lethargy flux
        elow, eup, phl = d[:, 0], d[:, 1], d[:, 2]
        contrib = np.zeros(len(elow))
        for i in range(len(elow)):
            a, b = max(elow[i], lo), min(eup[i], hi)
            if b <= a:
                continue
            u = np.linspace(np.log(a), np.log(b), npts)
            contrib[i] = phl[i] * np.trapezoid(sigma_at(np.exp(u), exs, sxs), u)
        table = np.c_[elow, eup, phl, contrib]
        ngam = float(np.sum(phl * np.log(np.clip(eup / np.maximum(elow, lo), 1.0, None))))
        mode = "binned lethargy flux (constant E dPhi/dE per bin)"
    else:                                                     # pointwise lethargy flux
        col = (flux_col or 2) - 1
        e, phl = d[:, 0], d[:, col]
        u = np.linspace(np.log(lo), np.log(hi), 20000)
        phl_u = np.exp(np.interp(u, np.log(e), np.log(phl)))
        integrand = sigma_at(np.exp(u), exs, sxs) * phl_u
        edges = np.exp(np.linspace(np.log(lo), np.log(hi), 41))
        contrib = np.array([np.trapezoid(integrand[(u >= np.log(a)) & (u <= np.log(b))],
                                         u[(u >= np.log(a)) & (u <= np.log(b))])
                            for a, b in zip(edges[:-1], edges[1:])])
        table = np.c_[edges[:-1], edges[1:],
                      np.exp(np.interp(np.log(np.sqrt(edges[:-1] * edges[1:])), np.log(e), np.log(phl))),
                      contrib]
        uu = np.linspace(np.log(lo), np.log(e[-1]), 20000)
        ngam = float(np.trapezoid(np.exp(np.interp(uu, np.log(e), np.log(phl))), uu))
        mode = f"pointwise lethargy flux (column {col + 1}, log-log interpolation)"
    return float(np.sum(table[:, 3])), table, mode, ngam


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="BurialDating input file (16 columns)")
    ap.add_argument("--flux", default="data/EAR1-gflux", help="photon lethargy flux file [MeV, /pulse]")
    ap.add_argument("--flux-col", type=int, default=None, help="1-based column of E dPhi/dE (forces pointwise mode)")
    ap.add_argument("--xs", default="data/197Au.gn", help="197Au(g,n) cross section [MeV, b]")
    ap.add_argument("--bif", type=float, default=None, help="photon beam interception factor (default: BIF of the 196Au rows)")
    ap.add_argument("--mu-rho", type=float, default=MU_RHO_AU, help="Au mass attenuation coefficient [cm2/g]; 0 = no attenuation")
    ap.add_argument("--ppp", type=float, default=PROTONS_PER_PULSE, help="protons per pulse of the flux normalisation")
    ap.add_argument("--table", default=None, help="optional output file for the per-bin yield contributions")
    a = ap.parse_args()

    rows = [ln.split() for ln in open(a.input) if ln.strip() and not ln.lstrip().startswith("#")]
    rows = [r for r in rows if r[6] in LINES_196AU]
    if not rows:
        sys.exit("no 196Au rows (line 21/22) in input file")
    r0 = rows[0]
    mass, diam_mm, thick_mm = float(r0[3]), float(r0[4]), float(r0[5])
    tirr, twait, tcount, nprot = float(r0[11]), float(r0[12]), float(r0[13]), float(r0[14])
    bif = a.bif if a.bif is not None else float(r0[15])

    area = np.pi * (0.05 * diam_mm) ** 2                     # cm2
    n_atoms = mass / M_AU * NA
    n_areal = n_atoms / area                                  # atoms/cm2
    rho_t = mass / area                                       # g/cm2
    mut = a.mu_rho * rho_t
    f_att = (1.0 - np.exp(-mut)) / mut if mut > 0 else 1.0

    exs, sxs = load_xs(a.xs)
    I_bph, table, mode, ngam = yield_integral(a.flux, a.flux_col, exs, sxs)   # barn * photons/pulse
    y_pulse = bif * f_att * n_areal * I_bph * 1e-24          # 196Au atoms / pulse
    npulses = nprot / a.ppp
    n196 = y_pulse * npulses
    lam = np.log(2.0) / T_HALF_196AU
    R = n196 / tirr
    fsat = 1.0 - np.exp(-lam * tirr)
    A0 = R * fsat

    print(f"# 197Au(g,n)196Au activation by the prompt in-beam photon flux")
    print(f"# input         : {a.input}   (sample {r0[2]}, area {r0[0]})")
    print(f"# flux          : {a.flux}  -> {mode}")
    print(f"# cross section : {a.xs}  (threshold {exs[np.nonzero(sxs)[0][0] - 1]:.3f} MeV)")
    print(f"# sample        : m = {mass:.4f} g, d = {diam_mm:.1f} mm, t = {thick_mm:.4f} mm -> "
          f"N = {n_atoms:.4e} atoms, n = {n_areal:.4e} at/cm2 ({rho_t:.4f} g/cm2)")
    print(f"# BIF (photons) : {bif:.3f}    photon attenuation f_att = {f_att:.4f} (mu/rho = {a.mu_rho} cm2/g)")
    print(f"# irradiation   : N_p = {nprot:.4e} -> {npulses:.4e} pulses of {a.ppp:.1e} p; "
          f"t_irr = {tirr:.0f} s, t_wait = {twait:.0f} s, t_count = {tcount:.0f} s")
    print(f"# photons/pulse (full beam) above (g,n) threshold = {ngam:.4e}")
    print(f"# flux-averaged sigma above threshold = {I_bph / ngam * 1e3:.2f} mb")
    print(f"# Int sigma*phi_L dlnE         = {I_bph:.5e} b*photons/pulse")
    print(f"# 196Au produced per pulse      = {y_pulse:.5e}")
    print(f"# 196Au produced (total)        = {n196:.5e}")
    print(f"# production rate R             = {R:.5e} /s ;  saturation factor = {fsat:.5f}")
    print(f"# A0 (end of irradiation)       = {A0:.5e} Bq  ({A0 / mass:.5e} Bq/g)")
    print(f"# A at start of counting        = {A0 * np.exp(-lam * twait):.5e} Bq")
    print(f"#{'line':>5} {'Egam[keV]':>10} {'Igam':>9} {'eps':>10} {'C_calc(g,n)':>12} {'C_exp':>11} {'(g,n)/exp':>10}")
    for r in rows:
        eg, ig, eps, cexp = float(r[7]), float(r[8]), float(r[9]), float(r[10])
        c = A0 / lam * np.exp(-lam * twait) * (1.0 - np.exp(-lam * tcount)) * eps * ig
        print(f" {r[6]:>5} {eg:>10.3f} {ig:>9.3e} {eps:>10.3e} {c:>12.4e} {cexp:>11.4e} {c / cexp:>10.4f}")
    if a.table:
        np.savetxt(a.table, table, fmt="%.6e",
                   header="Elow[MeV] Eup[MeV] EdPhi/dE[/pulse] contribution_to_Int_sigma_phiL_dlnE[b*photons/pulse]")


if __name__ == "__main__":
    main()
