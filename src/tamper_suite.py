#!/usr/bin/env python3
"""Adversarial tamper and refusal suite for PC-2462.
Every test mutates an isolated temporary copy (never touches the repo) and asserts
that verification cleanly REJECTS the tampered artifact with non-zero exit code
(and exact exit code 2 for -O / PYTHONOPTIMIZE refusal).

Usage:
  python3 -B src/tamper_suite.py --verify
"""

import argparse
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

if sys.flags.optimize:
    print("ERROR: Python -O / PYTHONOPTIMIZE is refused.", file=sys.stderr)
    sys.exit(2)

ROOT = pathlib.Path(__file__).resolve().parent.parent


def run_cmd(cmd, cwd, env=None):
    e = dict(os.environ)
    e["PYTHONDONTWRITEBYTECODE"] = "1"
    e["PYTHONHASHSEED"] = "0"
    if env:
        e.update(env)
    return subprocess.run(cmd, cwd=cwd, env=e, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


def make_copy(tmp_dir):
    dst = pathlib.Path(tmp_dir) / "repo_copy"
    shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc", "*.pyo", "zerilli_solver"))
    return dst


def mutate_json(path, fn):
    d = json.loads(path.read_text())
    fn(d)
    path.write_text(json.dumps(d, indent=2, sort_keys=True) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    if not args.verify:
        return

    tests = []

    def add(name, fn):
        tests.append((name, fn))

    # --- Refusal tests (PYTHONOPTIMIZE / -O must exit 2) ---
    for script, flag in [
        ("src/prove_theorem_1.py", "--verify"),
        ("src/prove_theorem_2.py", "--verify"),
        ("src/prove_theorem_3.py", "--verify"),
        ("src/extract_sxs.py", "--verify-summary"),
        ("src/analyze_comparison.py", "--verify"),
        ("src/audit_literature.py", "--verify"),
        ("src/build_manifest.py", "--verify"),
        ("src/tamper_suite.py", "--verify"),
    ]:
        def _mk_opt(sc=script, fl=flag):
            def _t():
                r = run_cmd([sys.executable, "-O", sc, fl], ROOT)
                return r.returncode == 2
            return _t
        add(f"refuse_dash_O_{pathlib.Path(script).stem}", _mk_opt())

    add("refuse_PYTHONOPTIMIZE_verify_sh", lambda: run_cmd(["bash", "verify.sh"], ROOT, env={"PYTHONOPTIMIZE": "1"}).returncode == 2)

    # --- Theorem 1 tamper tests ---
    def t1_mut(fn, target="data/results_t1.json", cmd=("src/prove_theorem_1.py", "--verify")):
        def _t():
            with tempfile.TemporaryDirectory() as td:
                cp = make_copy(td)
                mutate_json(cp / target, fn)
                return run_cmd([sys.executable, "-B", *cmd], cp).returncode != 0
        return _t

    add("t1_tamper_pot_diff", t1_mut(lambda d: d["identities_zero"].update({"V_mp_minus_V_zerilli": "1"})))
    add("t1_tamper_horizon_A", t1_mut(lambda d: d["horizon_jumps_r2"].update({"A_at_2_float": 2.0})))
    add("t1_tamper_flux_ratio", t1_mut(lambda d: d.update({"flux_ratio_float": 2.0})))
    add("t1_tamper_bracket_lead", t1_mut(lambda d: d.update({"dac_eq14_bracket_lead": "1/2"})))
    add("t1_tamper_r100_delta", t1_mut(lambda d: d["r0_truncation_table"]["100"].update({"delta_newt_u400": 0.12})))

    # --- Theorem 2 tamper tests ---
    def t2_mut(fn):
        return t1_mut(fn, "data/results_t2.json", ("src/prove_theorem_2.py", "--verify"))

    add("t2_tamper_nu_c", t2_mut(lambda d: d.update({"nu_c_schwarzschild_l2n0": 0.25})))
    add("t2_tamper_moment_m2", t2_mut(lambda d: d["leaver_moments"].update({"m2": "1 + alpha**2"})))
    add("t2_tamper_c7_coeff", t2_mut(lambda d: d["l2_coeff_prefactors"].update({"c7_exact_no_sqrt3": "191/5"})))
    add("t2_tamper_alpha5_supp", t2_mut(lambda d: d["gaussian_suppression_table"]["5"].update({"suppression_factor": 1.0e6})))
    add("t2_tamper_kerr_K06", t2_mut(lambda d: d["kerr_isco_table"][6].update({"K_over_K0": 2.5})))

    # --- Theorem 3 tamper tests ---
    def t3_mut(fn):
        return t1_mut(fn, "data/results_t3.json", ("src/prove_theorem_3.py", "--verify"))

    add("t3_tamper_price_l2", t3_mut(lambda d: d["exponent_table"]["2"].update({"lin_scri_h": -3})))
    add("t3_tamper_nl_exponent", t3_mut(lambda d: d["exponent_table"]["2"].update({"nl_timelike_second_order_2504_06224": -7})))
    add("t3_tamper_compact_coeff", t3_mut(lambda d: d.update({"noncompact_integral_tau1_coeff": "1/4"})))
    add("t3_tamper_N4_lebesgue", t3_mut(lambda d: d["extrapolation_operator_24r"]["N4"].update({"lebesgue_L1": 1.0})))

    # --- SXS extractor summary tamper tests ---
    def sxs_mut(fn):
        return t1_mut(fn, "data/sxs_table1_summary.json", ("src/extract_sxs.py", "--verify-summary"))

    add("sxs_tamper_md5", sxs_mut(lambda d: d["simulations"]["3994"]["input_files"]["Lev3_Strain_N2_h5"].update({"md5": "0" * 32})))
    add("sxs_tamper_filename", sxs_mut(lambda d: d["simulations"]["3994"]["input_files"]["Lev3_Strain_N2_h5"].update({"caltechdata_filename": "wrong.h5"})))
    add("sxs_tamper_norm_diff", sxs_mut(lambda d: d["simulations"]["3994"]["runs"]["Lev3_N2"].update({"wigner_norm_diff": 1e-3})))

    # --- Theorem 5 tamper tests ---
    def t5_mut(fn):
        return t1_mut(fn, "data/results_t5.json", ("src/analyze_comparison.py", "--verify"))

    add("t5_tamper_nr_D0_jump", t5_mut(lambda d: d["key_comparisons"].update({"nr_D0_100_to_400_u400_pct": 50.0})))
    add("t5_tamper_lin_r0_jump", t5_mut(lambda d: d["key_comparisons"].update({"lin_r0_100_to_400_N2_u400_pct": 1.0})))
    add("t5_tamper_r0_sweep_100", t5_mut(lambda d: d["r0_sweep"][0].update({"excess_3994_matched_N2_u400_pct": 0.0})))
    add("t5_tamper_rw_alpha4", t5_mut(lambda d: d["rw_spectral_suppression_summary"].update({"alpha4_ratio_to_alpha0": 0.5})))
    add("t5_tamper_scri_r800_u400", t5_mut(lambda d: d["linear_scri_plus_extrapolation"]["r0_800_h100"]["400"].update({"R2_invR_10k_20k_40k": 1.9e-6})))
    add("t5_tamper_lin_n2_to_n4", t5_mut(lambda d: d["N2_to_N4_shift_comparison"].update({"lin_r0_800_u400_pct": 0.0})))

    # --- Audit tamper tests ---
    def aud_mut(fn):
        return t1_mut(fn, "data/audit_report.json", ("src/audit_literature.py", "--verify"))

    add("aud_tamper_flip_AUD01_flag", aud_mut(lambda d: d["checked_by_calculation"][0].update({"flagged": False})))
    add("aud_tamper_flip_AUD06_flag", aud_mut(lambda d: d["checked_by_calculation"][5].update({"flagged": False})))
    add("aud_tamper_flip_AUD13_flag", aud_mut(lambda d: d["checked_by_calculation"][12].update({"flagged": False})))
    add("aud_tamper_count", aud_mut(lambda d: d.update({"checked_by_calculation_count": 99})))

    # --- Manifest, forbidden file, and leak hygiene tamper tests ---
    def man_tamper_readme():
        with tempfile.TemporaryDirectory() as td:
            cp = make_copy(td)
            (cp / "README.md").write_text((cp / "README.md").read_text() + "tamper\n")
            return run_cmd([sys.executable, "-B", "src/build_manifest.py", "--verify"], cp).returncode != 0

    def man_extra_pdf():
        with tempfile.TemporaryDirectory() as td:
            cp = make_copy(td)
            (cp / "bad.pdf").write_bytes(b"%PDF-1.4")
            return run_cmd([sys.executable, "-B", "src/build_manifest.py", "--verify"], cp).returncode != 0

    def man_extra_h5():
        with tempfile.TemporaryDirectory() as td:
            cp = make_copy(td)
            (cp / "bad.h5").write_bytes(b"HDF5")
            return run_cmd([sys.executable, "-B", "src/build_manifest.py", "--verify"], cp).returncode != 0

    def man_secret_leak():
        with tempfile.TemporaryDirectory() as td:
            cp = make_copy(td)
            fake_path = "/" + "pscr" + "atch/sd/x/synthetic_token_dir/secret\n"
            (cp / "leak.txt").write_text(fake_path)
            return run_cmd([sys.executable, "-B", "src/build_manifest.py", "--verify"], cp).returncode != 0

    def man_deleted_file():
        with tempfile.TemporaryDirectory() as td:
            cp = make_copy(td)
            (cp / "data" / "results_t1.json").unlink()
            return run_cmd([sys.executable, "-B", "src/build_manifest.py", "--verify"], cp).returncode != 0

    add("manifest_tamper_readme", man_tamper_readme)
    add("manifest_reject_pdf", man_extra_pdf)
    add("manifest_reject_h5", man_extra_h5)
    add("manifest_reject_leak_path", man_secret_leak)
    add("manifest_reject_deleted_file", man_deleted_file)

    failed = []
    for name, fn in tests:
        ok = False
        try:
            ok = bool(fn())
        except Exception:
            ok = False
        if not ok:
            failed.append(name)
            print(f"FAIL {name}", file=sys.stderr)
    if failed:
        raise SystemExit(f"TAMPER_SUITE_FAIL {len(failed)}/{len(tests)}: {failed}")
    print(f"TAMPER_SUITE_OK rejected={len(tests)}/{len(tests)}")


if __name__ == "__main__":
    main()
