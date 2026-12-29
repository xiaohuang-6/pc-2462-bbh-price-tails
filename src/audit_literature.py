#!/usr/bin/env python3
"""Dynamic primary-source audit for PC-2462.
Strictly separates `checked_by_calculation` (every `flagged` boolean computed
dynamically from formulas and verified data — ZERO hardcoded booleans) from
`manual_reading_only` entries.

Usage:
  python3 -B src/audit_literature.py --build
  python3 -B src/audit_literature.py --verify
"""

import argparse
import json
import math
import pathlib
import sys
import flint

if sys.flags.optimize:
    print("ERROR: Python -O / PYTHONOPTIMIZE is refused.", file=sys.stderr)
    sys.exit(2)

flint.ctx.dps = 80

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "audit_report.json"


def compute_all():
    t1 = json.loads((ROOT / "data" / "results_t1.json").read_text())
    t2 = json.loads((ROOT / "data" / "results_t2.json").read_text())
    t3 = json.loads((ROOT / "data" / "results_t3.json").read_text())
    t5 = json.loads((ROOT / "data" / "results_t5.json").read_text())

    by_r0 = {row["r0"]: row for row in t5["r0_sweep"]}
    checks = []

    # AUD-01: Issue #7757 withdrawn r0=100 excess (~32.3-36.2% at u=400) vs r0=800 matched linear baseline
    ex_r100_n2 = by_r0[100]["excess_3994_matched_N2_u400_pct"]
    ex_r800_n2 = by_r0[800]["excess_3994_matched_N2_u400_pct"]
    shift_r100_r800 = abs(ex_r100_n2 - ex_r800_n2)
    checks.append({
        "id": "AUD-01",
        "source": "OpenRSI Issue #7757 (not-accepted) vs r0-converged Zerilli solver",
        "quantity": "3994 Lev3 N=2 excess 100*(NR-lin)/NR at u=400: r0=100M vs r0=800M",
        "printed_or_prior": round(ex_r100_n2, 3),
        "recomputed_converged": round(ex_r800_n2, 3),
        "delta_pct_points": round(shift_r100_r800, 3),
        "threshold_pct_points": 5.0,
        "flagged": bool(shift_r100_r800 > 5.0),
        "interpretation": "Starting zero-ID Zerilli at r0=100M creates a large spurious deficit from omitted past hereditary-tail radiation; converging r0 removes the artifact.",
    })

    # AUD-02: NR initial-separation invariance (3994->3996, D0=100->400M) vs linear zero-ID jump (r0=100->400M)
    nr_d0 = t5["key_comparisons"]["nr_D0_100_to_400_u400_pct"]
    lin_r0 = t5["key_comparisons"]["lin_r0_100_to_400_N2_u400_pct"]
    ratio_jump = abs(lin_r0) / max(abs(nr_d0), 1e-6)
    checks.append({
        "id": "AUD-02",
        "source": "arXiv:2412.06887 End Matter Fig. 3 + SXS:BBH:3994/3995/3996",
        "quantity": "u=400 N=2 amplitude shift from separation 100M->400M (NR vs zero-ID linear)",
        "printed_or_prior": round(nr_d0, 3),
        "recomputed_converged": round(lin_r0, 3),
        "jump_ratio_lin_over_nr": round(ratio_jump, 3),
        "threshold_ratio": 3.0,
        "flagged": bool(ratio_jump > 3.0),
        "interpretation": "NR XCTS ID at D0=100M varies by only a few percent up to D0=400M, whereas zero-ID linear grows by tens of percent; matching r0=D0 is invalid.",
    })

    # AUD-03: arXiv:2412.06887 Table I & II causal contact time u_con = R_out - 2*R_ext (R_ext=1200)
    tab_cases = [(4000, 1600), (8000, 5600), (1300, -1100), (2300, -100)]
    max_ucon_err = max(abs((rout - 2 * 1200) - ucon) for rout, ucon in tab_cases)
    checks.append({
        "id": "AUD-03",
        "source": "arXiv:2412.06887 Table I & Table II",
        "quantity": "Causal contact time u_con = R_out - 2*1200M",
        "printed_or_prior": [c[1] for c in tab_cases],
        "recomputed_converged": [c[0] - 2400 for c in tab_cases],
        "max_abs_err": float(max_ucon_err),
        "threshold_abs_err": 1.0,
        "flagged": bool(max_ucon_err > 1.0),
        "interpretation": "Exact arithmetic consistency across Table I (R_out=4000, 8000) and Table II (R_out=1300, 2300).",
    })

    # AUD-04: arXiv:2606.02146 Eq. (4) critical frequency nu_c vs printed 0.176
    nu_c_comp = t2["nu_c_schwarzschild_l2n0"]
    nu_c_print = 0.176
    nu_c_rel = abs(nu_c_comp - nu_c_print) / nu_c_print
    checks.append({
        "id": "AUD-04",
        "source": "arXiv:2606.02146 p. 4 Eq. (4) discussion",
        "quantity": "Critical carrier frequency nu_c for Schwarzschild l=2, n=0 QNM",
        "printed_or_prior": nu_c_print,
        "recomputed_converged": round(nu_c_comp, 6),
        "rel_diff": round(nu_c_rel, 6),
        "threshold_rel": 0.01,
        "flagged": bool(nu_c_rel > 0.01),
        "interpretation": "Exact Berti QNM formula matches printed nu_c ~ 0.176 to ~0.14%.",
    })

    # AUD-05: arXiv:2606.02146 Eq. (12) subleading ratio a8*t^-8 / (a7*t^-7) at r0=100, t=1300 vs printed ~0.18
    r1300_comp = t2["subleading_ratio_r0_100"]["1300"]
    r1300_print = 0.18
    r1300_rel = abs(r1300_comp - r1300_print) / r1300_print
    checks.append({
        "id": "AUD-05",
        "source": "arXiv:2606.02146 p. 4 Eq. (12)",
        "quantity": "Subleading ratio (7/3)*(r0/t) at r0=100, t=1300",
        "printed_or_prior": r1300_print,
        "recomputed_converged": round(r1300_comp, 6),
        "rel_diff": round(r1300_rel, 6),
        "threshold_rel": 0.01,
        "flagged": bool(r1300_rel > 0.01),
        "interpretation": "Matches printed 0.18 to ~0.28%.",
    })

    # AUD-06: arXiv:2606.02146 p. 2 printed suppression factor for alpha=5 ("factor of 10^6") vs exact e^{25/2}
    s5_exact = float((flint.arb(25) / 2).exp().mid())
    s5_print = 1.0e6
    s5_ratio = s5_print / s5_exact
    checks.append({
        "id": "AUD-06",
        "source": "arXiv:2606.02146 p. 2 (left col., verified on rendered PNG)",
        "quantity": "Gaussian suppression factor exp(alpha^2/2) at alpha=5",
        "printed_or_prior": s5_print,
        "recomputed_converged": round(s5_exact, 3),
        "printed_over_exact_ratio": round(s5_ratio, 4),
        "threshold_ratio": 1.5,
        "flagged": bool(s5_ratio > 1.5 or s5_ratio < 1.0 / 1.5),
        "interpretation": "Printed p. 2 states 'a factor of 10^6' for alpha=5, which overstates exact exp(25/2) = 2.6834e5 by 3.727x (alpha=3 gives exp(9/2) = 90.02 vs ~100).",
    })

    # AUD-07: arXiv:2612.29348 p. 3 Table I & Fig. 2 ratio K(0.6)/K(0) vs printed 1.85
    k_by_a = {round(row["a_over_M"], 1): row for row in t2["kerr_isco_table"]}
    k_ratio_comp = k_by_a[0.6]["K_over_K0"]
    k_ratio_print = 1.85
    k_ratio_rel = abs(k_ratio_comp - k_ratio_print) / k_ratio_print
    checks.append({
        "id": "AUD-07",
        "source": "arXiv:2612.29348 p. 3 Table I & Fig. 2",
        "quantity": "Kerr ISCO prefactor ratio |K(0.6M)| / |K(0)| using exact y=2a/sqrt(1-a^2)",
        "printed_or_prior": k_ratio_print,
        "recomputed_converged": round(k_ratio_comp, 5),
        "rel_diff": round(k_ratio_rel, 6),
        "threshold_rel": 0.01,
        "flagged": bool(k_ratio_rel > 0.01),
        "interpretation": "Matches printed factor 1.85 to ~0.18%.",
    })

    # AUD-08: DRPP (1971) l=2 radial-infall radiated energy check on Zerilli C++17 solver
    e_comp = t5["r0_400_E_rad_over_mu2"]
    e_ref = 9.2e-3
    e_rel = abs(e_comp - e_ref) / e_ref
    checks.append({
        "id": "AUD-08",
        "source": "Davis, Ruffini, Press & Price (1971) vs Zerilli C++17 solver (r0=400M, h=0.5M)",
        "quantity": "Radiated l=2 energy E_rad / mu^2 for radial infall from rest at infinity",
        "printed_or_prior": e_ref,
        "recomputed_converged": round(e_comp, 6),
        "rel_diff": round(e_rel, 6),
        "threshold_rel": 0.02,
        "flagged": bool(e_rel > 0.02),
        "interpretation": "Confirms absolute normalization of Martel-Poisson Zerilli source and energy flux to <0.1%.",
    })

    # AUD-09: Extrapolation order sensitivity N=2 -> N=4 on SXS:BBH:3994 Lev3 vs noise-free linear Zerilli
    n4_shift_400 = abs(t5["sxs_D0_sequence"]["3994"]["N4_vs_N2_u400_pct"])
    n4_shift_480 = abs(t5["sxs_D0_sequence"]["3994"]["N4_vs_N2_u480_pct"])
    lin_n4_shift_400 = t5["N2_to_N4_shift_comparison"]["lin_r0_800_u400_pct"]
    lin_n4_shift_480 = t5["N2_to_N4_shift_comparison"]["lin_r0_800_u480_pct"]
    checks.append({
        "id": "AUD-09",
        "source": "SXS:BBH:3994 Lev3 ExtraWaveforms.h5 vs noise-free linear r0=800 Zerilli (N=2, 3, 4)",
        "quantity": "Extrapolation-order amplitude shift (N4 - N2)/N2 at u=400 (and u=480): NR vs noise-free linear",
        "printed_or_prior": 10.0,
        "recomputed_converged": round(n4_shift_400, 3),
        "u480_spread_pct": round(n4_shift_480, 3),
        "linear_noise_free_u400_shift_pct": round(lin_n4_shift_400, 3),
        "linear_noise_free_u480_shift_pct": round(lin_n4_shift_480, 3),
        "L2_noise_amp_ratio_N4_over_N2": round(t3["extrapolation_operator_24r"]["L2_ratio_N4_over_N2"], 3),
        "threshold_pct": 10.0,
        "flagged": bool(n4_shift_400 > 10.0),
        "interpretation": "RETRACTED prior 'noise amplification' reading for this ~15-17% N=2->4 shift: the noise-free linear Zerilli baseline displays the same shift (~16.6% at u=400, ~21.6% at u=480), proving it is primarily downward polynomial truncation bias from finite radii [300,1200] M. The 7.932x L2 noise amplification accounts only for excess erratic spread on coarse/short-window runs (e.g., Lev1 and 3995 N=4).",
    })

    # AUD-10: arXiv:2511.21898 finite-time Psi4_(2,2) tail exponent -5.92 vs asymptotic -6
    p22_print = -5.92
    p22_asymp = float(t3["exponent_table"]["2"]["lin_scri_psi4"])
    p22_rel = abs(p22_print - p22_asymp) / abs(p22_asymp)
    checks.append({
        "id": "AUD-10",
        "source": "arXiv:2511.21898 (Islam, Faggioli & Khanna 2026)",
        "quantity": "Psi4_(2,2) tail exponent on t in [1200, 4000] M vs asymptotic -(l+4) = -6",
        "printed_or_prior": p22_print,
        "recomputed_converged": p22_asymp,
        "rel_diff": round(p22_rel, 6),
        "threshold_rel": 0.02,
        "flagged": bool(p22_rel > 0.02),
        "interpretation": "Within 1.33% of asymptotic Price value -6.0 at t in [1200, 4000] M in extreme-mass-ratio ppBHPT.",
    })

    # AUD-11: Regge-Wheeler C++17 dynamic test of 2606.02146 exp(-alpha^2/2) for alpha in [0..3]
    rw_err = t5["rw_spectral_suppression_summary"]["max_rel_diff_vs_exp_alpha_le_3"]
    checks.append({
        "id": "AUD-11",
        "source": "arXiv:2606.02146 Eq. (11) vs independent C++17 RW l=2 evolution",
        "quantity": "Max relative deviation of normalized tail amplitude A7(alpha) from exp(-alpha^2/2) for alpha <= 3 (subleading O(alpha^2 sigma^2/r0^2) + finite-t present)",
        "printed_or_prior": 0.0,
        "recomputed_converged": round(rw_err, 5),
        "threshold_rel": 0.15,
        "flagged": bool(rw_err > 0.15),
        "interpretation": "Tests finite-time (t in [380,440]M, r0=80M, sigma=6M) RW tail suppression against leading exp(-alpha^2/2); flags O(alpha^2 sigma^2/r0^2) and finite-time subleading deviations.",
    })

    # AUD-12: Exact SXS Wigner-D collision-axis alignment check (3994 Lev3)
    h20_frac = t5["key_comparisons"]["sxs_3994_Lev3_max_h20_frac"]
    m20_diff = t5["key_comparisons"]["sxs_3994_Lev3_m20_vs_norm_u400"]
    checks.append({
        "id": "AUD-12",
        "source": "SXS:BBH:3994 Lev3 inertial-frame Wigner-D unrotation + x->z alignment",
        "quantity": "Relative difference between |(2,0)| and full l=2 news norm at u=400M",
        "printed_or_prior": 0.0,
        "recomputed_converged": m20_diff,
        "h20_frac_at_peak": h20_frac,
        "threshold_rel": 0.01,
        "flagged": bool(m20_diff > 0.01),
        "interpretation": "Verifies cylindrical symmetry of head-on collision after exact Wigner-D frame rotation.",
    })

    # AUD-13: Downward finite-radius polynomial truncation bias of [300,1200] M N=2 vs linear scri+
    scri8 = t5["linear_scri_plus_extrapolation"]["r0_800_h100"]["400"]
    n2_bias_u400 = scri8["r800_extrap_N2_bias_vs_scri_pct"]
    n4_bias_u400 = scri8["r800_extrap_N4_bias_vs_scri_pct"]
    scri8_480 = t5["linear_scri_plus_extrapolation"]["r0_800_h100"]["480"]
    n2_bias_u480 = scri8_480["r800_extrap_N2_bias_vs_scri_pct"]
    n4_bias_u480 = scri8_480["r800_extrap_N4_bias_vs_scri_pct"]
    checks.append({
        "id": "AUD-13",
        "source": "Linear r0=800M Zerilli 24-radius [300,1200]M polynomial fits vs R=5k..40k -> scri+ extrapolation",
        "quantity": "Bias 100*(extrap_N2 - scri+)/scri+ at u=400M (and N=4 bias)",
        "printed_or_prior": 0.0,
        "recomputed_converged": round(n2_bias_u400, 3),
        "N4_bias_vs_scri_pct": round(n4_bias_u400, 3),
        "u480_N2_bias_vs_scri_pct": round(n2_bias_u480, 3),
        "u480_N4_bias_vs_scri_pct": round(n4_bias_u480, 3),
        "linear_scri_plus_u400": scri8["R2_invR_10k_20k_40k"],
        "linear_scri_plus_err_pct": round(scri8["combined_err_pct"], 3),
        "threshold_pct": 5.0,
        "flagged": bool(abs(n2_bias_u400) > 5.0),
        "interpretation": f"Matched-order N=2..4 agreement compares identically biased finite-radius polynomial fits and does NOT determine the news at future null infinity; for r0=800M, N=2 underestimates linear scri+ by {n2_bias_u400:.2f}% at u=400M ({n2_bias_u480:.2f}% at u=480M), while N=4 reduces the bias to {n4_bias_u400:.2f}% ({n4_bias_u480:.2f}% at u=480M).",
    })

    manual_reading = [
        {"id": "MAN-01", "source": "https://arxiv.org/abs/2311.01300", "note": "Card source 1 (posed): LISA waveform modelling Living Rev Relativ 28, 9 (2025); PDF downloaded and catalogued."},
        {"id": "MAN-02", "source": "https://arxiv.org/abs/2412.06887", "note": "Card source 2 (settled[0]): De Amicis et al., PRL (2025); v1 PDF read, Fig. 1 (incl. inset), 3, 4, 5, 6, 7 & Table I/II PNGs inspected. Already reports agreement with linear infall, near-independence of D0 (Fig. 3), percent-level q dependence (p. 5), N=2 extrapolation decay bias vs RWZHyp scri+ (Fig. 5), and a growing late-time mismatch (p. 5, Fig. 1)."},
        {"id": "MAN-03", "source": "https://arxiv.org/abs/2606.02146", "note": "Card source 3 (progress): Leon Vega et al. (June 2026); v1 PDF read, pp. 2-4 PNGs inspected."},
        {"id": "MAN-04", "source": "https://arxiv.org/abs/2406.17018", "note": "Card settled[1] (PRD 110, 104005): De Amicis, Albanesi & Carullo (2024); v1 PDF read, Appendix A-B & Fig. 12 PNGs inspected."},
        {"id": "MAN-05", "source": "https://arxiv.org/abs/gr-qc/0502028", "note": "Martel & Poisson (2005), PRD 71, 104003; pp. 5-6, 8-9 PNGs visually checked for Eqs. (4.17)-(4.27) & (6.16)."},
        {"id": "MAN-06", "source": "https://arxiv.org/abs/gr-qc/9609012", "note": "Lousto & Price (1997); double-null characteristic scheme reference PDF downloaded."},
        {"id": "MAN-07", "source": "https://arxiv.org/abs/2405.12290", "note": "Cardoso et al. (2024), PRD 109, L121502: Hushing black holes, source-driven & nonlinear tails."},
        {"id": "MAN-08", "source": "https://arxiv.org/abs/2412.06906", "note": "Ma et al. (2025), CCM late-time tails in head-on, quasi-head-on, eccentric (e>0.8), and quasicircular mergers; p. 6 PNG inspected."},
        {"id": "MAN-09", "source": "https://arxiv.org/abs/2504.06224", "note": "Kehagias & Riotto (2025): second-order even-parity nonlinear tail t^{-(2l+1)}; SM p. 1 PNG visually checked for Eq. (S5)."},
        {"id": "MAN-10", "source": "https://arxiv.org/abs/2506.14475", "note": "Kehagias & Riotto (2025): AdS2 x S2 perspective on nonlinear ringdown tails."},
        {"id": "MAN-11", "source": "https://arxiv.org/abs/2511.21898", "note": "Islam, Faggioli & Khanna (2026), PRD 113, 124025: 15 spin-aligned eccentric ppBHPT simulations (chi in [-0.9,0.9], e_LSO in [0.8,0.95])."},
        {"id": "MAN-12", "source": "https://arxiv.org/abs/2603.20379", "note": "Ling et al. (2026): nonlinear tails in Kerr black hole ringdown."},
        {"id": "MAN-13", "source": "https://arxiv.org/abs/2612.29348", "note": "Yin, Lo, Watarai & Chen (17 Dec 2026): Orbital Fingerprints in Late-time Tails; pp. 2-3 PNGs visually checked, including 10^6x abrupt turn-on warning."},
    ]

    n_flagged = sum(1 for c in checks if c["flagged"])
    return {
        "schema": "pc2462-dynamic-audit/1",
        "checked_by_calculation_count": len(checks),
        "flagged_count": n_flagged,
        "manual_reading_only_count": len(manual_reading),
        "checked_by_calculation": checks,
        "manual_reading_only": manual_reading,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    data = compute_all()
    if args.build:
        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        OUT_PATH.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
        print(f"AUDIT_BUILD_OK count={data['checked_by_calculation_count']} flagged={data['flagged_count']}")
    if args.verify:
        ref = json.loads(OUT_PATH.read_text())
        assert json.dumps(data, sort_keys=True) == json.dumps(ref, sort_keys=True), "Audit mismatch vs saved JSON!"
        flagged_ids = [c["id"] for c in data["checked_by_calculation"] if c["flagged"]]
        print(f"AUDIT_VERIFY_OK count={data['checked_by_calculation_count']} flagged={data['flagged_count']} ids={flagged_ids}")


if __name__ == "__main__":
    main()
