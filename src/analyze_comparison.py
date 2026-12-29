#!/usr/bin/env python3
"""Theorem 5 (PC-2462): Quantitative comparison of r0-converged C++17 Zerilli linear
baseline against all 6 public SXS Table I full-GR head-on simulations (3991, 3994, 3995,
3996, 3997, 3998) across Lev1/2/3 and extrapolation orders N=2,3,4, plus grid/radius
convergence and RW spectral-suppression check.

Usage:
  python3 -B src/analyze_comparison.py --build
  python3 -B src/analyze_comparison.py --verify
"""

import argparse
import json
import math
import pathlib
import sys

if sys.flags.optimize:
    raise SystemExit("ERROR: Python -O / PYTHONOPTIMIZE is refused.")

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "results_t5.json"


def pct_excess(nr, lin):
    return 100.0 * (nr - lin) / nr


def compute_all():
    zer = json.loads((ROOT / "data" / "zerilli_results.json").read_text())
    sxs = json.loads((ROOT / "data" / "sxs_table1_summary.json").read_text())
    t1 = json.loads((ROOT / "data" / "results_t1.json").read_text())

    zruns = zer["zerilli_runs"]
    sims = sxs["simulations"]

    # 1. Static quadrupole unit test and DRPP (1971) energy check
    static_err = float(zer["static_quadrupole_rel_err"])
    drpp_l2_ref = 9.2e-3
    r100_h05 = zruns["r0_100_h050_R5k"]
    r400_h05 = zruns["r0_400_h050_R5k"]
    r800_h10 = zruns["r0_800_h100_R5k"]

    # 2. Grid convergence (r0=100: h=1.0 -> 0.5 -> 0.25) and outer radius check (r0=400: R=5k -> 10k)
    r100_h10 = zruns["r0_100_h100_R5k"]
    r100_h025 = zruns["r0_100_h025_R5k"]
    r400_R10k = zruns["r0_400_h050_R10k"]
    r400_R20k = zruns["r0_400_h050_R20k"]

    def rel_diff(a, b):
        return abs(a - b) / max(abs(b), 1e-30)

    conv_checks = {
        "r0_100_u400_h100_vs_h025_rel": rel_diff(r100_h10["far"]["rms_over_nu"][3], r100_h025["far"]["rms_over_nu"][3]),
        "r0_100_u400_h050_vs_h025_rel": rel_diff(r100_h05["far"]["rms_over_nu"][3], r100_h025["far"]["rms_over_nu"][3]),
        "r0_100_u480_h050_vs_h025_rel": rel_diff(r100_h05["far"]["rms_over_nu"][4], r100_h025["far"]["rms_over_nu"][4]),
        "r0_100_Erad_h050_vs_h025_rel": rel_diff(r100_h05["far"]["E_rad_over_mu2"], r100_h025["far"]["E_rad_over_mu2"]),
        "r0_400_u400_R5k_vs_R10k_rel": rel_diff(r400_h05["far"]["rms_over_nu"][3], r400_R10k["far"]["rms_over_nu"][3]),
        "r0_400_u480_R5k_vs_R10k_rel": rel_diff(r400_h05["far"]["rms_over_nu"][4], r400_R10k["far"]["rms_over_nu"][4]),
        "r0_400_u400_R10k_vs_R20k_rel": rel_diff(r400_R10k["far"]["rms_over_nu"][3], r400_R20k["far"]["rms_over_nu"][3]),
        "r0_400_u480_R10k_vs_R20k_rel": rel_diff(r400_R10k["far"]["rms_over_nu"][4], r400_R20k["far"]["rms_over_nu"][4]),
        "r0_400_R20k_rms_over_nu": r400_R20k["far"]["rms_over_nu"],
        "r0_400_p_R5k": r400_h05["far"]["p_300_400"],
        "r0_400_p_R10k": r400_R10k["far"]["p_300_400"],
        "r0_400_p_R20k": r400_R20k["far"]["p_300_400"],
        "r0_400_u400_h100_vs_h050_rel": rel_diff(zruns["r0_400_h100_R5k"]["far"]["rms_over_nu"][3], r400_h05["far"]["rms_over_nu"][3]),
        "r0_400_u480_h100_vs_h050_rel": rel_diff(zruns["r0_400_h100_R5k"]["far"]["rms_over_nu"][4], r400_h05["far"]["rms_over_nu"][4]),
    }

    # 3. Linear r0-convergence sweep and comparison against SXS:BBH:3994 Lev3 N=2,3,4
    s3994 = sims["3994"]["runs"]
    nr_3994_N2_400 = s3994["Lev3_N2"]["rms_over_nu"][3]
    nr_3994_N2_480 = s3994["Lev3_N2"]["rms_over_nu"][4]
    nr_3994_N3_400 = s3994["Lev3_N3"]["rms_over_nu"][3]
    nr_3994_N3_480 = s3994["Lev3_N3"]["rms_over_nu"][4]
    nr_3994_N4_400 = s3994["Lev3_N4"]["rms_over_nu"][3]
    nr_3994_N4_480 = s3994["Lev3_N4"]["rms_over_nu"][4]

    r0_tags = [
        ("100", "r0_100_h050_R5k"),
        ("200", "r0_200_h050_R5k"),
        ("300", "r0_300_h050_R5k"),
        ("400", "r0_400_h050_R5k"),
        ("600", "r0_600_h100_R5k"),
        ("800", "r0_800_h100_R5k"),
    ]
    r0_sweep = []
    # Also compare to Theorem 1 Eq. (14) predicted missing fraction relative to r0=800
    lin800_400 = r800_h10["far"]["rms_over_nu"][3]
    lin800_480 = r800_h10["far"]["rms_over_nu"][4]
    for r0_str, tag in r0_tags:
        rz = zruns[tag]
        lin_far_400 = rz["far"]["rms_over_nu"][3]
        lin_far_480 = rz["far"]["rms_over_nu"][4]
        lin_N2_400 = rz["extrap_N2"]["rms_over_nu"][3]
        lin_N2_480 = rz["extrap_N2"]["rms_over_nu"][4]
        lin_N3_400 = rz["extrap_N3"]["rms_over_nu"][3]
        lin_N3_480 = rz["extrap_N3"]["rms_over_nu"][4]
        lin_N4_400 = rz["extrap_N4"]["rms_over_nu"][3]
        lin_N4_480 = rz["extrap_N4"]["rms_over_nu"][4]
        r0_sweep.append({
            "r0": int(r0_str),
            "h": rz["h"],
            "far_u400": lin_far_400,
            "far_u480": lin_far_480,
            "far_p_300_400": rz["far"]["p_300_400"],
            "far_deficit_vs_r800_u400_pct": 100.0 * (lin800_400 - lin_far_400) / lin800_400,
            "far_deficit_vs_r800_u480_pct": 100.0 * (lin800_480 - lin_far_480) / lin800_480,
            "t1_dac_eq14_miss_u400_pct": 100.0 * t1["r0_truncation_table"][r0_str]["dac_eq14_missing_frac_u400"],
            "t1_dac_eq14_miss_u480_pct": 100.0 * t1["r0_truncation_table"][r0_str]["dac_eq14_missing_frac_u480"],
            "extrap_N2_u400": lin_N2_400,
            "extrap_N2_u480": lin_N2_480,
            "extrap_N3_u400": lin_N3_400,
            "extrap_N3_u480": lin_N3_480,
            "extrap_N4_u400": lin_N4_400,
            "extrap_N4_u480": lin_N4_480,
            "extrap_N2_quench_vs_far_u400_pct": 100.0 * (lin_far_400 - lin_N2_400) / lin_far_400,
            "extrap_N2_quench_vs_far_u480_pct": 100.0 * (lin_far_480 - lin_N2_480) / lin_far_480,
            "excess_3994_matched_N2_u400_pct": pct_excess(nr_3994_N2_400, lin_N2_400),
            "excess_3994_matched_N3_u400_pct": pct_excess(nr_3994_N3_400, lin_N3_400),
            "excess_3994_matched_N4_u400_pct": pct_excess(nr_3994_N4_400, lin_N4_400),
            "excess_3994_matched_N2_u480_pct": pct_excess(nr_3994_N2_480, lin_N2_480),
            "excess_3994_matched_N3_u480_pct": pct_excess(nr_3994_N3_480, lin_N3_480),
            "excess_3994_matched_N4_u480_pct": pct_excess(nr_3994_N4_480, lin_N4_480),
            "excess_3994_N2_vs_far_u400_pct": pct_excess(nr_3994_N2_400, lin_far_400),
            "excess_3994_N2_vs_far_u480_pct": pct_excess(nr_3994_N2_480, lin_far_480),
        })

    # 4. SXS Table I invariance tests (initial separation D0=100,200,400 & mass ratio q=1,2,3)
    d0_seq = {}
    for sim, d0 in [("3994", 100), ("3995", 200), ("3996", 400)]:
        r32 = sims[sim]["runs"]["Lev3_N2"]
        r22 = sims[sim]["runs"]["Lev2_N2"]
        r12 = sims[sim]["runs"]["Lev1_N2"]
        r33 = sims[sim]["runs"]["Lev3_N3"]
        r34 = sims[sim]["runs"]["Lev3_N4"]
        d0_seq[sim] = {
            "D0": d0,
            "Lev3_N2_u140_to_480": r32["rms_over_nu"],
            "Lev3_N2_p_300_400": r32["p_300_400"],
            "Lev3_N3_p_300_400": r33["p_300_400"],
            "Lev3_N4_p_300_400": r34["p_300_400"],
            "Lev2_vs_Lev3_u400_pct": 100.0 * (r22["rms_over_nu"][3] - r32["rms_over_nu"][3]) / r32["rms_over_nu"][3],
            "Lev1_vs_Lev3_u400_pct": 100.0 * (r12["rms_over_nu"][3] - r32["rms_over_nu"][3]) / r32["rms_over_nu"][3],
            "N4_vs_N2_u400_pct": 100.0 * (r34["rms_over_nu"][3] - r32["rms_over_nu"][3]) / r32["rms_over_nu"][3],
            "N4_vs_N2_u480_pct": 100.0 * (r34["rms_over_nu"][4] - r32["rms_over_nu"][4]) / r32["rms_over_nu"][4],
            "matched_vs_r800_N2_u400_pct": pct_excess(r32["rms_over_nu"][3], r800_h10["extrap_N2"]["rms_over_nu"][3]),
            "matched_vs_r800_N3_u400_pct": pct_excess(r33["rms_over_nu"][3], r800_h10["extrap_N3"]["rms_over_nu"][3]),
            "matched_vs_r800_N4_u400_pct": pct_excess(r34["rms_over_nu"][3], r800_h10["extrap_N4"]["rms_over_nu"][3]),
            "matched_vs_r800_N2_u480_pct": pct_excess(r32["rms_over_nu"][4], r800_h10["extrap_N2"]["rms_over_nu"][4]),
            "matched_vs_r800_N3_u480_pct": pct_excess(r33["rms_over_nu"][4], r800_h10["extrap_N3"]["rms_over_nu"][4]),
            "matched_vs_r800_N4_u480_pct": pct_excess(r34["rms_over_nu"][4], r800_h10["extrap_N4"]["rms_over_nu"][4]),
        }

    q_seq = {}
    for sim, q_lbl in [("3991", "1"), ("3997", "2"), ("3998", "3")]:
        r32 = sims[sim]["runs"]["Lev3_N2"]
        r33 = sims[sim]["runs"]["Lev3_N3"]
        r34 = sims[sim]["runs"]["Lev3_N4"]
        q_seq[sim] = {
            "q": float(q_lbl),
            "Lev3_N2_u140_to_400": r32["rms_over_nu"][:4],
            "Lev3_N2_u480": r32["rms_over_nu"][4],
            "Lev3_N2_p_300_400": r32["p_300_400"],
            "matched_vs_r800_N2_u400_pct": pct_excess(r32["rms_over_nu"][3], r800_h10["extrap_N2"]["rms_over_nu"][3]),
            "matched_vs_r800_N3_u400_pct": pct_excess(r33["rms_over_nu"][3], r800_h10["extrap_N3"]["rms_over_nu"][3]),
            "matched_vs_r800_N4_u400_pct": pct_excess(r34["rms_over_nu"][3], r800_h10["extrap_N4"]["rms_over_nu"][3]),
        }

    d0_jump_nr_u400 = 100.0 * (sims["3996"]["runs"]["Lev3_N2"]["rms_over_nu"][3] - sims["3994"]["runs"]["Lev3_N2"]["rms_over_nu"][3]) / sims["3994"]["runs"]["Lev3_N2"]["rms_over_nu"][3]
    d0_jump_lin_u400 = 100.0 * (r400_h05["extrap_N2"]["rms_over_nu"][3] - r100_h05["extrap_N2"]["rms_over_nu"][3]) / r100_h05["extrap_N2"]["rms_over_nu"][3]
    d0_jump_lin_far_u400 = 100.0 * (r400_h05["far"]["rms_over_nu"][3] - r100_h05["far"]["rms_over_nu"][3]) / r100_h05["far"]["rms_over_nu"][3]
    q_spread_u400_pct = 100.0 * (
        max(q_seq[k]["Lev3_N2_u140_to_400"][3] for k in ("3991", "3997", "3998"))
        - min(q_seq[k]["Lev3_N2_u140_to_400"][3] for k in ("3991", "3997", "3998"))
    ) / q_seq["3991"]["Lev3_N2_u140_to_400"][3]

    # 5. Dynamic check of Regge-Wheeler spectral suppression (2606.02146)
    rw = zer["rw_spectral_suppression"]
    rw_max_rel_alpha_le_3 = max(x["rel_diff_vs_exp"] for x in rw if x["alpha"] <= 3.0)
    rw_alpha4_supp = rw[-1]["ratio_to_alpha0"]

    return {
        "theorem": "T5_sxs_vs_r0_converged_zerilli_comparison",
        "static_quadrupole_rel_err": static_err,
        "drpp_1971_l2_ref": drpp_l2_ref,
        "r0_100_E_rad_over_mu2": r100_h05["far"]["E_rad_over_mu2"],
        "r0_400_E_rad_over_mu2": r400_h05["far"]["E_rad_over_mu2"],
        "convergence_checks": conv_checks,
        "r0_sweep": r0_sweep,
        "sxs_D0_sequence": d0_seq,
        "sxs_q_sequence": q_seq,
        "key_comparisons": {
            "nr_D0_100_to_400_u400_pct": d0_jump_nr_u400,
            "lin_r0_100_to_400_N2_u400_pct": d0_jump_lin_u400,
            "lin_r0_100_to_400_far_u400_pct": d0_jump_lin_far_u400,
            "nr_q123_spread_u400_pct": q_spread_u400_pct,
            "r0_100_vs_r800_far_u400_deficit_pct": 100.0 * (lin800_400 - r100_h05["far"]["rms_over_nu"][3]) / lin800_400,
            "r0_400_vs_r800_far_u400_deficit_pct": 100.0 * (lin800_400 - r400_h05["far"]["rms_over_nu"][3]) / lin800_400,
            "r0_600_vs_r800_far_u400_deficit_pct": 100.0 * (lin800_400 - zruns["r0_600_h100_R5k"]["far"]["rms_over_nu"][3]) / lin800_400,
            "r0_600_vs_r800_far_u480_deficit_pct": 100.0 * (lin800_480 - zruns["r0_600_h100_R5k"]["far"]["rms_over_nu"][4]) / lin800_480,
            "sxs_3994_Lev3_max_h20_frac": sims["3994"]["runs"]["Lev3_N2"]["h20_frac_at_peak"],
            "sxs_3994_Lev3_m20_vs_norm_u400": sims["3994"]["runs"]["Lev3_N2"]["m20_vs_norm_rel_diff_u400"],
        },
        "rw_spectral_suppression_summary": {
            "max_rel_diff_vs_exp_alpha_le_3": rw_max_rel_alpha_le_3,
            "alpha4_ratio_to_alpha0": rw_alpha4_supp,
            "alpha4_theory_exp": math.exp(-8.0),
            "points": rw,
        },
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
        print(f"T5_BUILD_OK -> {OUT_PATH}")
    if args.verify:
        ref = json.loads(OUT_PATH.read_text())
        assert json.dumps(data, sort_keys=True) == json.dumps(ref, sort_keys=True), "T5 mismatch vs saved JSON!"
        kc = data["key_comparisons"]
        print(
            f"T5_VERIFY_OK nr_D0_jump={kc['nr_D0_100_to_400_u400_pct']:.2f}% "
            f"lin_r0_jump={kc['lin_r0_100_to_400_N2_u400_pct']:.2f}% "
            f"r600_vs_r800_u400={kc['r0_600_vs_r800_far_u400_deficit_pct']:.2f}%"
        )


if __name__ == "__main__":
    main()
