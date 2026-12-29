# PC-2462 — Late-Time Price Power-Law Tails: $r_0$-Converged Zerilli Baseline & Full-GR SXS Table I Audit

Partial result for OpenRSI Physics Commons problem **[PC-2462 (`PC-002462`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2462)**: *Excitation amplitude and identification of late-time Price power-law tails in full-GR binary black hole mergers*.

## Summary of Findings

- **Resolves the `r0 = 100 M` artifact behind rejected submission `#7757`.** Initializing a zero-field linear Zerilli ($\ell=2,m=0$) radial-infall solver at $r_0 = 100M$ omits earlier hereditary-tail radiation and artificially suppresses the late-time news by **`34.94%`** at $u=400M$ relative to $r_0 = 800M$ ($R_{\mathrm{obs}} = 5000M$). Converging $r_0 \in \{100, 200, 300, 400, 600, 800\}\,M$ brings the **matched-order finite-radius comparison** ($R\in[300,1200]\,M$, $N=2,3,4$) against full-GR **`SXS:BBH:3994` Lev3** to **`+0.21%` ($N=2$), `+0.11%` ($N=3$), `-0.76%` ($N=4$)** at $u=400M$ and **`-1.12%`, `-1.52%`, `-3.13%`** at $u=480M$ — in contrast to the spurious `+30.9%` to `+39.8%` excess at $r_0=100M$.
- **Important caveat on `N=2 -> N=4` shift and null infinity ($\mathscr{I}^+$):** The matched-order sub-percent agreement compares **identically processed finite-radius polynomial fits ($R\in[300,1200]\,M$)** and does **not** determine the NR news at future null infinity $\mathscr{I}^+$ (the public CaltechDATA SXS v3.0 records supply `N=2,3,4`, not the 24 raw finite-radius worldtubes). Our **noise-free** linear baseline displays the same `N=2 -> 4` shift (`r0=800M`: **`+16.62%`** at $u=400M$, **`+21.63%`** at $u=480M$) as `3994` (`+15.49%`, `+19.26%`), retracting any "noise amplification" reading of that shift: it is primarily **downward polynomial truncation bias** relative to $\mathscr{I}^+$ (linear $r_0=800M$ radial extrapolation from $R_{\mathrm{obs}}=5\text{k}\text{–}40\text{k}\,M$ yields **`(2.3556 ± 0.0261)e-6`** at $u=400M$, `±1.11%` combined / `±0.095%` radial-model spread, placing `extrap_N2` at **`-17.57%`** and `N=4` at **`-3.88%`**; at $u=480M$: **`(1.4845 ± 0.0224)e-6`**, `N=2` **`-22.61%`**, `N=4` **`-5.87%`**). The $7.932\times$ $L^2$ Vandermonde noise amplification ($\Lambda_2=6.571, \Lambda_4=52.491$) explains only excess erratic spread on coarse/short-window runs (`Lev1`, `3995 N=4`).
- **Relation to prior findings in `arXiv:2412.06887`:** De Amicis et al. (`arXiv:2412.06887`, PRL 2025) **already report** agreement of these head-on runs with linear test-particle infall, near-independence of initial separation $D_0 = 100, 200, 400M$ (End Matter Fig. 3), percent-level mass-ratio dependence across $q=1,2,3$ (p. 5, Fig. 1), and downward decay bias of `N=2` extrapolation from $[300,1200]\,M$ vs `RWZHyp` $\mathscr{I}^+$ (End Matter Fig. 5). Our comparison adds: (i) reproducible quantitative public-data tables across all 6 Table I runs, `Lev1/2/3`, and `N=2,3,4` via `src/extract_sxs.py` (`D_0`: `+1.64%` NR vs `+43.87%` zero-ID linear; $q$: `1.97%` spread; `3996` `Lev2 vs Lev3 = -8.84%`); (ii) the `#7757` `r0=100M` diagnosis and closed-form truncation law $\Delta_{\mathrm{trunc}}^{\mathrm{news}}(Y)$; (iii) linear $\mathscr{I}^+$ radial extrapolation (`5k..40k M`) with error bar; and (iv) a contrast with the **growing late-time mismatch** in `arXiv:2412.06887` Fig. 1 (where their `RWZHyp` curve drops to $p \approx -2.18$ and $\sim 1.1\times 10^{-6}$ at $u=400M$ vs NR $p \approx -1.80$ to $-1.91$ and $\sim 1.9\times 10^{-6}$): our identically extrapolated `r0=800M` zero-radiation-reaction linear baseline yields $p(300..400)=-1.762$ ($p(350..450)=-1.828$) at `N=2` — tracking `3994` (`-1.719`, `-1.825`) — with slightly **negative** excess at $u=480M$ (`-1.12%` to `-3.13%`), so it does not reproduce a growing positive (`NR > linear`) mismatch in this window (untested differences include `RWZHyp`'s unprinted starting radius $r_0$, EOB radiation reaction, post-peak mismatch alignment, and `N=2` vs $\mathscr{I}^+$ comparison).
- **Certifies spectral suppression (`arXiv:2606.02146`) and Kerr ISCO spin suppression (`arXiv:2612.29348`).** Proves exact Fourier/Leaver factorization $e^{-\alpha^2/2}$, Schwarzschild critical frequency $\nu_c = 0.176246$, Kerr exponent $y(a)=ma/\sqrt{M^2-a^2}$ ($|\mathcal{K}(0.6)|/|\mathcal{K}(0)| = 1.8466$ vs printed `1.85`), and verifies $e^{-\alpha^2/2}$ dynamically in a causally disconnected 1+1D Regge–Wheeler C++17 evolution (`4,158x` suppression at $\alpha=4$).
- **Dynamic primary-source audit (`13` calculation-checked, `6` flagged, `13` manual-reading-only; zero hardcoded booleans):** surfaces `AUD-06` (`arXiv:2606.02146` p. 2 prints `"10^6"` at $\alpha=5$ vs exact $e^{25/2} = 2.6834\times 10^5$, `3.727x`) and `AUD-13` (downward `N=2` truncation bias `-17.57%` vs linear $\mathscr{I}^+$ at $u=400M$) alongside `AUD-01`, `AUD-02`, `AUD-09` (retracted noise-amplification reading), and `AUD-11`.

## Repository Layout

- `proof.md` — full theorem statements, exact identities, tables, and honest limitations.
- `log.md` — chronological log of all caught bugs and Revision 1 review fixes.
- `src/zerilli_solver.cpp` — zero-dependency ISO C++17 (`-Wall -Wextra -Wpedantic -Werror`) double-null jump-corrected Zerilli ($\ell=2,m=0$) solver ($R_{\mathrm{obs}} = 5\text{k}\text{–}40\text{k}\,M$) + 24-radius SXS extrapolation + Regge–Wheeler spectral-suppression check.
- `src/extract_sxs.py` — pure `h5py`/`numpy`/`bz2` RPDMB decoder, exact Cayley–Klein Wigner-$D^{(\ell=2)}$ unrotation, and $x\to z$ alignment reproducing `data/sxs_table1_summary.json` byte-identically from the 30 public CaltechDATA SXS v3.0 files (`--download`, `--build`, `--verify-summary`).
- `src/prove_theorem_1.py` — Martel–Poisson source, horizon-regular jumps, energy-flux factor, closed-form $r_0$ truncation law (`SymPy` + 80-dps `python-flint`/`mpmath`).
- `src/prove_theorem_2.py` — Spectral suppression (`arXiv:2606.02146`) and Kerr prograde ISCO spin suppression (`arXiv:2612.29348`).
- `src/prove_theorem_3.py` — Price vs second-order nonlinear exponents (`arXiv:2504.06224`), compact cancellation (`arXiv:2406.17018`), and 80-dps 24-radius extrapolation operator.
- `src/analyze_comparison.py` — Full-GR SXS Table I vs $r_0$-converged Zerilli comparison, linear $\mathscr{I}^+$ radial extrapolation with error bars, and `N=2 -> N=4` shift comparison (`data/results_t5.json`).
- `src/audit_literature.py` — Dynamic primary-source audit (`data/audit_report.json`).
- `src/tamper_suite.py` — Adversarial tamper and `-O`/`PYTHONOPTIMIZE` (`exit 2`) refusal suite.
- `src/build_manifest.py` — SHA-256 manifest verifier with forbidden-file and secret/path leak checks.
- `data/` — deterministic JSON outputs and compact derived SXS Table I summary (`sxs_table1_summary.json`, storing exact CaltechDATA filenames, download URLs, byte sizes, MD5, and SHA-256 digests; **zero raw HDF5/PDF/`.tex` redistributed**).
- `trace/events.jsonl` — redacted `pc-trace/1` provenance log.
- `verify.sh` — end-to-end deterministic verification script (refuses `PYTHONOPTIMIZE` / `-O` with `exit 2`).

## Reproduce

1. Offline end-to-end verification (does not require the ~234 MiB raw SXS HDF5 files):

```bash
./verify.sh
```

2. Optional end-to-end reproduction of `data/sxs_table1_summary.json` directly from the 30 public CaltechDATA SXS v3.0 files (`SXS:BBH:3991, 3994, 3995, 3996, 3997, 3998`, DOIs `10.26138/SXS:BBH:<id>v3.0`; `rights` field unset in the CaltechDATA API metadata, ~234 MiB total, MD5 + byte sizes checked automatically):

```bash
python3 -B src/extract_sxs.py --download --sxs-dir /tmp/sxs_raw
python3 -B src/extract_sxs.py --build --sxs-dir /tmp/sxs_raw --out /tmp/sxs_table1_summary.json
cmp -s /tmp/sxs_table1_summary.json data/sxs_table1_summary.json && echo BYTE_IDENTICAL
```

Requires `g++` (C++17), `python3` with `sympy`, `python-flint`, `mpmath`, `numpy`, and `h5py` (standard library only for C++17; `numpy`/`h5py` only needed for `src/extract_sxs.py --build`).

## Licensing

- Code (`src/`, `verify.sh`): Apache-2.0.
- Documentation, proofs, derived data summaries, and redacted trace (`README.md`, `proof.md`, `log.md`, `data/`, `trace/`): CC BY 4.0.
