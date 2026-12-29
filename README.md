# PC-2462 — Late-Time Price Power-Law Tails: $r_0$-Converged Zerilli Baseline & Full-GR SXS Table I Audit

Partial result for OpenRSI Physics Commons problem **[PC-2462 (`PC-002462`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-002462)**: *Excitation amplitude and identification of late-time Price power-law tails in full-GR binary black hole mergers*.

## Summary of Findings

- **Resolves the `r0 = 100 M` artifact behind rejected submission `#7757`.** Initializing a zero-field linear Zerilli ($\ell=2,m=0$) radial-infall solver at $r_0 = 100M$ omits earlier hereditary-tail radiation and artificially suppresses the late-time news by **`34.94%`** at $u=400M$ relative to $r_0 = 800M$ ($R_{\mathrm{obs}} = 5000M$). Converging $r_0 \in \{100, 200, 300, 400, 600, 800\}\,M$ brings the **matched-order** comparison against full-GR **`SXS:BBH:3994` Lev3** to **`+0.21%` ($N=2$), `+0.11%` ($N=3$), `-0.76%` ($N=4$)** at $u=400M$ and **`-1.12%`, `-1.52%`, `-3.13%`** at $u=480M$ — in contrast to the spurious `+30.9%` to `+39.8%` excess at $r_0=100M$.
- **Confirms `SXS:BBH:3994/3995/3996` initial-separation invariance and `3991/3997/3998` mass-ratio invariance.** Across all 6 public CaltechDATA Table I runs of De Amicis et al. (`arXiv:2412.06887`), decoded with exact Cayley–Klein Wigner-$D^{(\ell=2)}$ unrotation: $D_0 = 100\to 400M$ shifts NR at $u=400M$ by only **`+1.64%`** (vs **`+43.87%`** in zero-ID linear Zerilli $N=2$), and $q = 1, 2, 3$ spans only **`1.97%`**.
- **Quantifies finite-radius quenching and extrapolation-order noise amplification.** At $r_0=400M$, $R_{\mathrm{obs}} = 5{,}000 \to 10{,}000 \to 20{,}000\,M$ increases the news at $u=400M$ (`2.021e-6 -> 2.168e-6 -> 2.247e-6`) and flattens $p(300..400)$ (`-1.632 -> -1.578 -> -1.550`). On the 24 exact SXS radii $[300,\dots,1200]\,M$, 80-dps Arb proves $N=4$ magnifies white noise by **`7.932x`** over $N=2$ ($\Lambda_2=6.571, \Lambda_4=52.491$).
- **Certifies spectral suppression (`arXiv:2606.02146`) and Kerr ISCO spin suppression (`arXiv:2612.29348`).** Proves exact Fourier/Leaver factorization $e^{-\alpha^2/2}$, Schwarzschild critical frequency $\nu_c = 0.176246$, Kerr exponent $y(a)=ma/\sqrt{M^2-a^2}$ ($|\mathcal{K}(0.6)|/|\mathcal{K}(0)| = 1.8466$ vs printed `1.85`), and verifies $e^{-\alpha^2/2}$ dynamically in a causally disconnected 1+1D Regge–Wheeler C++17 evolution (`4,158x` suppression at $\alpha=4$).
- **Dynamic primary-source audit (`12` calculation-checked, `5` flagged, `13` manual-reading-only; zero hardcoded booleans):** surfaces `AUD-06` (`arXiv:2606.02146` p. 2 prints `"10^6"` at $\alpha=5$ vs exact $e^{25/2} = 2.6834\times 10^5$, `3.727x`) alongside `AUD-01`, `AUD-02`, `AUD-09`, and `AUD-11`.

## Repository Layout

- `proof.md` — full theorem statements, exact identities, tables, and honest limitations.
- `log.md` — chronological log of all caught bugs and fixes.
- `src/zerilli_solver.cpp` — zero-dependency ISO C++17 (`-Wall -Wextra -Wpedantic -Werror`) double-null jump-corrected Zerilli ($\ell=2,m=0$) solver + 24-radius SXS extrapolation + Regge–Wheeler spectral-suppression check.
- `src/prove_theorem_1.py` — Martel–Poisson source, horizon-regular jumps, energy-flux factor, closed-form $r_0$ truncation law (`SymPy` + 80-dps `python-flint`/`mpmath`).
- `src/prove_theorem_2.py` — Spectral suppression (`arXiv:2606.02146`) and Kerr prograde ISCO spin suppression (`arXiv:2612.29348`).
- `src/prove_theorem_3.py` — Price vs second-order nonlinear exponents (`arXiv:2504.06224`), compact cancellation (`arXiv:2406.17018`), and 80-dps 24-radius extrapolation operator.
- `src/analyze_comparison.py` — Full-GR SXS Table I vs $r_0$-converged Zerilli comparison (`data/results_t5.json`).
- `src/audit_literature.py` — Dynamic primary-source audit (`data/audit_report.json`).
- `src/tamper_suite.py` — 34-test adversarial tamper and `-O`/`PYTHONOPTIMIZE` refusal suite.
- `src/build_manifest.py` — SHA-256 manifest verifier with forbidden-file and secret/path leak checks.
- `data/` — deterministic JSON outputs and compact derived SXS Table I summary (`sxs_table1_summary.json`, with source CaltechDATA HDF5 SHA-256 digests; **zero raw HDF5/PDF/`.tex` redistributed**).
- `trace/events.jsonl` — redacted `pc-trace/1` provenance log.
- `verify.sh` — end-to-end deterministic verification script (refuses `PYTHONOPTIMIZE` / `-O`).

## Reproduce

```bash
./verify.sh
```

Requires `g++` (C++17), `python3` with `sympy`, `python-flint`, and `mpmath` (standard library only for C++17).

## Licensing

- Code (`src/`, `verify.sh`): Apache-2.0.
- Documentation, proofs, derived data summaries, and redacted trace (`README.md`, `proof.md`, `log.md`, `data/`, `trace/`): CC BY 4.0.
