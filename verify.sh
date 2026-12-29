#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Refuse PYTHONOPTIMIZE mode
if [ "${PYTHONOPTIMIZE:-0}" != "0" ] && [ -n "${PYTHONOPTIMIZE:-}" ]; then
  echo "ERROR: PYTHONOPTIMIZE is refused by verify.sh" >&2
  exit 2
fi

echo "=== PC-2462 VERIFICATION ==="
echo "[1/9] Manifest SHA-256, forbidden-file & leak-hygiene check"
python3 -B src/build_manifest.py --verify

echo "[2/9] Compile zero-dependency ISO C++17 Zerilli + RW solver (-Wall -Wextra -Wpedantic -Werror)"
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/zerilli_solver.cpp -o src/zerilli_solver
echo "CPP17_COMPILE_OK"

echo "[3/9] Replay C++17 Zerilli + RW solver & assert byte-identical output"
TMP_CPP="$(mktemp)"
trap 'rm -f "$TMP_CPP"' EXIT
./src/zerilli_solver "$TMP_CPP"
cmp -s "$TMP_CPP" data/zerilli_results.json
echo "CPP17_REPLAY_BYTE_IDENTICAL=YES"

echo "[4/9] Theorem 1 (Martel-Poisson source, jump regularity, r0 truncation law)"
python3 -B src/prove_theorem_1.py --verify

echo "[5/9] Theorem 2 (spectral suppression 2606.02146, Kerr ISCO 2612.29348)"
python3 -B src/prove_theorem_2.py --verify

echo "[6/9] Theorem 3 (Price vs nonlinear exponents, compact cancellation, 24-r extrap operator)"
python3 -B src/prove_theorem_3.py --verify

echo "[7/9] SXS Table I extractor summary, CaltechDATA metadata & Wigner-D invariants"
python3 -B src/extract_sxs.py --verify-summary

echo "[8/9] Theorem 5 (SXS Table I vs r0-converged Zerilli + scri+ extrap) + dynamic literature audit"
python3 -B src/analyze_comparison.py --verify
python3 -B src/audit_literature.py --verify

echo "[9/9] Adversarial tamper & refusal suite"
python3 -B src/tamper_suite.py --verify

PYC_COUNT="$(python3 -B -c 'import os; print(sum(1 for r,d,fs in os.walk(".") if ".git" not in r.split(os.sep) for f in fs if f.endswith((".pyc",".pyo"))))')"
echo "PYC_COUNT=${PYC_COUNT}"
test "$PYC_COUNT" -eq 0
echo "VERIFY_ALL_PASS=YES"
