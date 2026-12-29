# PC-2462 — Certified Partial Result: $r_0$-Converged Zerilli Baseline, Full-GR SXS Table I Audit, Spectral/Spin Suppression, and Tail Scaling Laws

**Problem:** [PC-2462 (`PC-002462`) · Excitation amplitude and identification of late-time Price power-law tails in full-GR binary black hole mergers](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2462)
**Status:** **Partial result** (strictly honest scope; eccentric/spinning comparable-mass full-GR mergers and unambiguous nonlinear-vs-linear tail separation at asymptotic $u \gg 10^3 M$ remain open).

---

## Theorem 1 — Exact Martel–Poisson $\ell=2,m=0$ Zerilli–Moncrief Source, Horizon-Regular Jump Conditions, and Finite-$r_0$ Hereditary-Tail Truncation Law

*Code:* `src/prove_theorem_1.py` $\to$ `data/results_t1.json` (`SymPy 1.14.0`, `python-flint 0.9.0` 80-dps Arb, `mpmath 1.4.1`).

1. **Exact potential equivalence.** For $f(r) = 1 - 2M/r$, $\mu = (\ell-1)(\ell+2) = 2n$, and $\Lambda(r) = \mu + 6M/r$, the covariant Martel–Poisson even-parity potential (`arXiv:gr-qc/0502028` Eq. (4.26)) equals the standard Zerilli potential identically (`V_mp - V_zerilli = 0`). For $\ell = 2$:
   $$V_Z^{(2)}(r) = \left(1 - \frac{2M}{r}\right)\frac{6(4r^3 + 4Mr^2 + 6M^2 r + 3M^3)}{r^3(2r + 3M)^2} = \frac{6}{r^2} - \frac{24M}{r^3} + \mathcal{O}(r^{-4}).$$
2. **Exact radial-infall distributional source.** For a particle of mass $m_p$ falling radially along $\theta = 0$ with energy per unit mass $E$ ($Q^a = Q^\flat = Q^\sharp = 0$), Eq. (4.27) reduces under $\tilde S = -f S_{\mathrm{even}} = F_*(t)\delta'(r_* - r_{p*}(t)) + G_*(t)\delta(r_* - r_{p*}(t))$ (verified by exact integration-by-parts identity `IBP_source_residual = 0`) at $E=1, M=1, m_p=1$ to:
   $$F_*(r) = -\frac{C(r-2)}{2r+3}, \qquad G_*(r) = \frac{C(r-2)(6r^2+8r-3)}{r^2(2r+3)^2}, \qquad C = \frac{4\sqrt{5\pi}}{3}.$$
   In the static Newtonian limit ($E = \sqrt{f}$, $M/r \to 0$), the exterior solution reproduces $\Psi_{\mathrm{ZM}}(r) r^2 = \frac{4\sqrt{5\pi}}{5} m_p r_p^2 = 3.170662\,m_p r_p^2$ exactly, and energy-flux matching to Martel–Poisson Eq. (6.16) gives $|r\dot h_{20}| = \sqrt{6}\,|\dot\Psi_{\mathrm{ZM}}|$ (`2.449490`).
3. **Horizon-regular double-null jump conditions.** With $v = dr_{p*}/dt = -\sqrt{2/r}$ and $a = d^2 r_{p*}/dt^2 = -f/r^2$, the exact jumps across $r_* = r_{p*}(t)$ are
   $$A = [\Psi] = -\frac{F_*}{1-v^2} = \frac{Cr}{2r+3}, \qquad B = [\partial_{r_*}\Psi] = -\frac{G_* + 2v\dot A + aA}{1-v^2},$$
   with $J_u = \frac{1}{2}(\dot A - (1+v)B)$, $J_v = \frac{1}{2}(\dot A + (1-v)B)$ satisfying $(1-v)J_u + (1+v)J_v - \dot A \equiv 0$. Because $1 - v^2 = f(r)$ cancels identically, both $A$ and $B$ are strictly finite at the event horizon:
   $$A(2) = \frac{8\sqrt{5\pi}}{21} = 1.509839, \qquad B(2) = -\frac{4\sqrt{5\pi}}{7} = -2.264758.$$
4. **Closed-form finite-$r_0$ hereditary-tail truncation law.** For the large-$r$ radial-infall propagator of De Amicis, Albanesi & Carullo (`arXiv:2406.17018` Eq. (14) and Eqs. (B1)–(B2)), the bracket $r(f_{20}^e - \partial_r g_{20}^e) - 3g_{20}^e = \frac{1}{4} - \frac{83M}{48r} + \frac{239M^2}{48r^2} + \mathcal{O}(r^{-3})$ approaches a nonzero constant $\frac{1}{4}$. Using $r(t') \sim (\frac{9M}{2})^{1/3}(-t')^{2/3}$ and free-fall time $T_0 = \frac{\sqrt{2}}{3}r_0^{3/2}$, truncating the past news integral at $T_0$ yields the exact closed-form missing fraction (80-dps quadrature residual `0.0`):
   $$\Delta_{\mathrm{trunc}}^{\mathrm{news}}(Y) = \frac{6Y^2 + 4Y + 1}{(Y+1)^4} = \frac{6}{Y^2} - \frac{20}{Y^3} + \frac{45}{Y^4} + \mathcal{O}(Y^{-5}), \qquad Y = \frac{T_0}{u},$$
   and for the strain, $\Delta_{\mathrm{trunc}}^{\mathrm{strain}}(Y) = \frac{3Y^2 + 3Y + 1}{(Y+1)^3}$. The asymptotic scaling $\Delta_{\mathrm{trunc}}^{\mathrm{news}} \sim 27u^2/r_0^3$ immediately explains why starting zero-field linear evolutions at $r_0 = 100M$ ($T_0 = 471.4M$) omits a large fraction of the $u = 400\text{–}480M$ hereditary tail while $r_0 \ge 400\text{–}800M$ converges rapidly.

| $r_0/M$ | $T_0^{\mathrm{Newt}}/M$ | Closed-form $\Delta_{\mathrm{Newt}}(u=400)$ | Eq. (14) integral missing ($u=400$) | Eq. (14) integral missing ($u=480$) |
|---:|---:|---:|---:|---:|
| 100 | 471.4 | 62.37% | 64.40% | 71.09% |
| 200 | 1333.3 | 22.97% | 24.71% | 30.41% |
| 300 | 2449.5 | 9.73% | 10.72% | 13.89% |
| 400 | 3771.2 | 4.84% | 5.41% | 7.20% |
| 600 | 6928.2 | 1.66% | 1.89% | 2.58% |
| 800 | 10666.7 | 0.75% | 0.86% | 1.18% |
| 1600 | 30169.9 | 0.10% | 0.12% | 0.16% |

*(The full strong-field Zerilli PDE reduces these fractions by roughly a factor of $\sim 1.8\text{–}2$ because the near-merger source contributes additional weight to the denominator; see Theorem 5.)*

---

## Theorem 2 — Spectral Tail Suppression (`arXiv:2606.02146`) and Kerr Prograde ISCO Spin Suppression (`arXiv:2612.29348`)

*Code:* `src/prove_theorem_2.py` $\to$ `data/results_t2.json` (`SymPy 1.14.0`, `python-flint 0.9.0` 80-dps Arb, `mpmath 1.4.1`).

1. **Exact Fourier and Leaver-moment factorization.** For oscillatory Gaussian initial data $\Psi_0(x) = A e^{-(x-r_0)^2/(2\sigma^2)}\cos(\nu(x-r_0))$ with $\alpha = \sigma\nu$, SymPy proves the exact spatial Fourier transform (`fourier_transform_diff = 0`, 80-dps quadrature error `0.0`):
   $$\tilde\Psi(\omega) = \sqrt{2\pi}\,A\sigma\,e^{i\omega r_0} e^{-\sigma^2(\omega^2+\nu^2)/2}\cosh(\sigma\alpha\omega), \qquad \tilde\Psi(0) = \sqrt{2\pi}\,A\sigma\,e^{i\omega r_0}\big|_{\omega=0} e^{-\alpha^2/2}.$$
   The exact cosine-Gaussian moments are $m_0 = 1$, $m_2 = 1 - \alpha^2$, $m_4 = \alpha^4 - 6\alpha^2 + 3$ (all odd moments vanish), reproducing the polynomial prefactors $\mathcal{B}_v^\ell$ and $\mathcal{B}_\psi^\ell$ in `arXiv:2606.02146` Eqs. (8) and (10) identically. For $\ell=2$ ($b_0^2=1, b_1^2=3$, $(2\ell+1)!!=15$), the exact asymptotic coefficients are $c_7 = \frac{192}{5}$ and $c_8 = \frac{448}{5}$ (matching Eq. (11) visually verified on printed p. 3), giving the normalization-independent subleading ratio (Eq. (12)):
   $$\frac{a_8 t^{-8}}{a_7 t^{-7}} = \frac{7}{3}\frac{r_0}{t} \quad (\text{at } r_0=100M:\; 0.778 \text{ at } t=300,\; 0.583 \text{ at } t=400,\; 0.1795 \text{ at } t=1300).$$
2. **Exact critical carrier frequency and Gaussian suppression factors.** From Eq. (4), the QNM-to-tail exponent vanishes at $\nu_c = \frac{(\omega_n^{\mathrm{Re}})^2 - (\omega_n^{\mathrm{Im}})^2}{2\omega_n^{\mathrm{Re}}}$. For the Schwarzschild $\ell=2,n=0$ QNM ($\omega_{20} = 0.37367168 - 0.08896232i$), 80-dps Arb yields $\nu_c = 0.17624594$ (matching printed $\simeq 0.176$). Exact suppression factors $e^{\alpha^2/2}$ are:
   - $\alpha=1$: `1.6487`; $\alpha=2$: `7.3891`; $\alpha=3$: **`90.0171`** (vs printed `~100`); $\alpha=4$: `2980.96`; $\alpha=5$: **`268337.29`** (vs printed `$10^6$` on p. 2 — a **`3.727x` overstatement**, flagged dynamically as `AUD-06`).
3. **Kerr prograde ISCO spin suppression.** With $r_\pm = M \pm \sqrt{M^2 - a^2}$, $\Omega_H = \frac{a}{2Mr_+}$, and $\kappa_H = \frac{r_+ - r_-}{4Mr_+}$, SymPy proves $y(a) = \frac{m\Omega_H}{\kappa_H} = \frac{ma}{\sqrt{M^2-a^2}}$ identically. Extracting $|\mathcal{K}(a)| = |c_{22}^{\mathrm{ISCO}}(a)|e^{\pi y(a)}$ from `arXiv:2612.29348` Table I ($m=2$) gives $|\mathcal{K}(0)| = 14.57$, peaking at $a/M = 0.6$ with $|\mathcal{K}(0.6)| = 26.9055$ and $|\mathcal{K}(0.6)|/|\mathcal{K}(0)| = \mathbf{1.8466}$ (matching printed `1.85` to `0.18%`), and $|\mathcal{K}(0.9)| = 24.5194$ ($e^{-\pi y(0.9)} = 2.322\times 10^{-6}$).

---

## Theorem 3 — Price vs Second-Order Nonlinear Exponents, Compact Cancellation, and 24-Radius SXS Extrapolation Operator

*Code:* `src/prove_theorem_3.py` $\to$ `data/results_t3.json` (`SymPy 1.14.0`, `python-flint 0.9.0` 80-dps Arb, `mpmath 1.4.1`).

1. **Self-similar wave reduction and exponent hierarchy (`arXiv:2504.06224`).** SymPy verifies that $q(t,r) = t^{-a}\phi(z)$ ($z = t/r$) reduces $(\partial_t^2 - \partial_r^2 + \ell(\ell+1)/r^2)q = 0$ to $(1-z^2)\phi'' - \frac{2}{z}(a+z^2)\phi' + (\ell(\ell+1) + a(a+1)/z^2)\phi = 0$ (matching SM p. 1 Eq. (S5) visually), and $\phi = z^a(z^2-1)^{-a/2}f(z)$ maps identically to the associated Legendre ODE $(1-z^2)f'' - 2zf' + (\ell(\ell+1) - a^2/(1-z^2))f = 0$ (`leg_diff = 0`). Regularity at $z\to\infty$ selects $a = \ell+1$, giving linear Price exponents $-(2\ell+3)$ (timelike) and $-(\ell+2), -(\ell+3), -(\ell+4)$ at $\mathscr{I}^+$ for $h, \dot h, \Psi_4$, compared to the second-order $r^{-2}$-sourced scaling $-(2\ell+1)$ (timelike, slower by $t^{+2}$). For $\ell=2$: timelike linear $-7$ vs nonlinear $-5$; $\mathscr{I}^+$ linear $h\sim u^{-4}$, $\dot h\sim u^{-5}$, $\Psi_4\sim u^{-6}$.
2. **Compact vs non-compact tail cancellation (`arXiv:2406.17018` Eq. (17)).** SymPy proves exact cancellation of the $\tau^{-1}, \tau^{-2}, \tau^{-3}$ coefficients for compact support $[T_{\mathrm{in}}, T_b]$, leaving $\frac{T_b^3 - T_{\mathrm{in}}^3}{3}\tau^{-4}$, whereas sending $T_{\mathrm{in}}\to\infty$ (infall from rest at infinity) leaves a non-vanishing leading $\frac{1}{3}\tau^{-1}$ strain term — matching the shallow intermediate-time effective exponents $p \approx -1.55$ to $-1.83$ observed in radial infall and head-on mergers.
3. **80-dps Vandermonde extrapolation operator on the 24 exact SXS radii $[300,\dots,1200]\,M$.** With polynomial reproduction residual identically `0` at 80-dps Arb:
   - $N=2$: $\Lambda_2 = \|w\|_1 = 6.571$, $\|w\|_2 = 1.640$, $\kappa(X^\top X) = 3.91\times 10^{12}$, $w\in[-0.317, 0.848]$.
   - $N=3$: $\Lambda_3 = 18.204$, $\|w\|_2 = 4.572$ (`2.788x` vs $N=2$), $\kappa = 9.09\times 10^{18}$, $w\in[-1.317, 2.645]$.
   - $N=4$: $\Lambda_4 = 52.491$, $\|w\|_2 = 13.005$ (**`7.932x`** vs $N=2$), $\kappa = 2.17\times 10^{25}$, $w\in[-3.726, 7.554]$.
   This explains why high-order extrapolation amplifies noise on **coarse-resolution** (`Lev1`) or **short-window** (`3995` $N=4$, which jumps `+28.32%` at $u=400$ and flips from `+8.62%` excess at $u=400$ to `-5.21%` at $u=480$) runs. However, it does **not** explain the smooth `+15.5%` to `+17.3%` upward shift from $N=2$ to $N=4$ in well-resolved runs (`3991`, `3994`, `3996`, `3997`, `3998`): our **noise-free** linear Zerilli baseline displays the same shift (`+16.62%` at $u=400$ and `+21.63%` at $u=480$ for $r_0=800M$), proving that the $N=2\to 4$ shift is predominantly **systematic downward truncation bias of low-order $1/R$ polynomial fits from $R\in[300,1200]\,M$** (Theorem 5).

---

## Theorem 4 — Zero-Dependency ISO C++17 Double-Null Zerilli Solver and Time-Domain Regge–Wheeler Cross-Check

*Code:* `src/zerilli_solver.cpp` (`g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`, deterministic replay verified byte-identical) $\to$ `data/zerilli_results.json`.

- **Independent validations:**
  - Flat-space static quadrupole ($V=6/r^2$, $r_p=100M$, $R_{\mathrm{obs}}=1200M$): relative error **`0.002455`** (`0.25%`).
  - Davis–Ruffini–Press–Price (1971) $\ell=2$ radiated energy ($E_{\mathrm{rad}}/\mu^2 \approx 9.2\times 10^{-3}$): **`9.236e-3`** ($r_0=100, h=0.5$), **`9.193e-3`** ($r_0=400, h=0.5$), **`9.158e-3`** ($r_0=800, h=1.0$).
  - Grid convergence ($r_0=100$, $h=1.0 \to 0.5 \to 0.25$, $R_{\mathrm{obs}}=5000M$): `u=400` differs by **`0.31%`** (`h=0.5` vs `0.25`) and `0.13%` (`h=1.0` vs `0.25`); at $r_0=400$, `h=1.0` vs `0.5` differs by **`0.008%`** at `u=400` and `0.006%` at `u=480`.
- **Two-parameter convergence ($r_0 \to \infty$ and $R_{\mathrm{obs}} \to \infty$):**
  - At $R_{\mathrm{obs}} = 5000M$, `r0 = 100 -> 200 -> 300 -> 400 -> 600 -> 800 M` converges rapidly: deficit vs $r_0 = 800M$ at $u=400$ drops **`+34.94%` $\to$ `+6.63%` $\to$ `+1.89%` $\to$ `+0.67%` $\to$ `-0.08%` $\to$ `0.00%`** (and at $u=480$, $r_0=600$ vs $800$ differs by `-0.03%`).
  - Moving $R_{\mathrm{obs}} = 5{,}000 \to 10{,}000 \to 20{,}000 \to 40{,}000\,M$ reveals classical $1/R_{\mathrm{obs}}$ finite-radius quenching and enables a direct radial extrapolation of the **linear** baseline to $\mathscr{I}^+$ (Table 5C below):
    - $r_0 = 400M$ ($h=0.5$): $u=400$: `2.0212e-6 -> 2.1683e-6 -> 2.2472e-6 -> 2.2879e-6`, $u=480$: `1.2379e-6 -> 1.3441e-6 -> 1.4016e-6 -> 1.4315e-6`, $p(300..400)$: `-1.632 -> -1.578 -> -1.550 -> -1.536` ($\to -1.521$ at $\mathscr{I}^+$).
    - $r_0 = 800M$ ($h=1.0$): $u=400$: `2.0347e-6 -> 2.1867e-6 -> 2.2689e-6 -> 2.3117e-6`, $u=480$: `1.2486e-6 -> 1.3592e-6 -> 1.4199e-6 -> 1.4517e-6`, $p(300..400)$: `-1.627 -> -1.569 -> -1.540 -> -1.524` ($\to -1.509$ at $\mathscr{I}^+$).
    - Quadratic-in-$1/R$ extrapolation (`10k, 20k, 40k`) for $r_0=800M$ yields **`(2.3556 ± 0.0261)e-6`** at $u=400M$ (**`±1.11%`** combined; radial-extrapolation model spread alone **`±0.095%`**, `R2` vs `R3` agree to `0.0018%`) and **`(1.4845 ± 0.0224)e-6`** at $u=480M$ (**`±1.51%`** combined; radial-model spread **`±0.13%`**).
- **Time-domain Regge–Wheeler test of `arXiv:2606.02146`:** On a causally disconnected grid ($x \in [-500, 1200]M$, $dx=0.25M$, $dt=0.125M$, $r_0 = r_{\mathrm{obs}} = 80M$, $\sigma = 6M$, $t \in [380, 440]M$), normalized late-time tail amplitudes $A_7(\alpha)/A_7(0)$ give `1.0000` ($\alpha=0$), `0.5946` ($\alpha=1$, `1.97%` vs $e^{-1/2}=0.6065$), `0.1247` ($\alpha=2$, `7.87%` vs $e^{-2}=0.1353$), `0.00912` ($\alpha=3$, `17.9%` vs $e^{-9/2}=0.01111$), and `2.405e-4` ($\alpha=4$, `28.3%` vs $e^{-8}=3.355\times 10^{-4}$ — **`4,158x` suppression**).

---

## Theorem 5 — Full-GR SXS Table I Comparison (`3991, 3994, 3995, 3996, 3997, 3998`) and Root-Cause Resolution of `#7757`

*Code:* `src/extract_sxs.py` $\to$ `data/sxs_table1_summary.json` (decodes all 30 public CaltechDATA SXS v3.0 RPDMB HDF5/JSON files — exact DOIs, record IDs, CaltechDATA filenames, download URLs, byte sizes, MD5, and SHA-256 recorded; raw HDF5 files ~234 MiB not redistributed — with exact Cayley–Klein Wigner-$D^{(\ell=2)}$ unrotation to the inertial frame; unitarity $<10^{-12}$, norm diff $<10^{-12}$, $x\to z$ alignment $|h_{20}|/\|h_2\| = 1.00000$ at peak and $2.76\times 10^{-5}$ relative difference vs full norm at $u=400$ for `3994 Lev3`), followed by `src/analyze_comparison.py` $\to$ `data/results_t5.json`.

**Prior findings already established in `arXiv:2412.06887`:** De Amicis et al. (`arXiv:2412.06887`, PRL 2025) **already report** (i) agreement of these head-on SXS runs with linear test-particle infall (Abstract, p. 5, Fig. 1), (ii) near-independence of initial separation $D_0 = 100, 200, 400M$ (`3994/3995/3996`, End Matter Fig. 3, pp. 10–11), (iii) percent-level mass-ratio dependence across $q = 1, 2, 3$ (`3991/3997/3998`, p. 5, Fig. 1), and (iv) finite-radius quenching and faster late-time decay of `N=2` extrapolation from $[300,1200]\,M$ relative to hyperboloidal $\mathscr{I}^+$ (`RWZHyp`, End Matter Fig. 5, p. 11). We do not claim priority on those qualitative findings; below we state explicitly what our reproducible audit adds, including how it relates to the **growing late-time mismatch** reported in `arXiv:2412.06887` p. 5 and Fig. 1.

### Table 5A — $r_0$-Convergence Sweep vs `SXS:BBH:3994` Lev3 (`N=2, 3, 4` Matched Extrapolation)

| Linear $r_0/M$ | $h/M$ | Far $u=400$ ($R=5k$) | Far $p(300..400)$ | Deficit vs $r_0=800$ | Matched $N=2,3,4$ excess at $u=400$ | Matched $N=2,3,4$ excess at $u=480$ |
|---:|---:|---:|---:|---:|---|---|
| 100 | 0.50 | `1.3237e-6` | `-2.104` | `+34.94%` | `+30.89%`, `+33.51%`, `+34.80%` | `+35.86%`, `+38.57%`, `+39.77%` |
| 200 | 0.50 | `1.8998e-6` | `-1.722` | `+6.63%` | `+4.40%`, `+5.27%`, `+5.32%` | `+4.60%`, `+5.46%`, `+5.11%` |
| 300 | 0.50 | `1.9963e-6` | `-1.652` | `+1.89%` | `+1.14%`, `+1.29%`, `+0.71%` | `+0.14%`, `+0.10%`, `-1.11%` |
| 400 | 0.50 | `2.0212e-6` | `-1.632` | `+0.67%` | `+0.57%`, `+0.52%`, `-0.28%` | `-0.71%`, `-1.04%`, `-2.55%` |
| 600 | 1.00 | `2.0364e-6` | `-1.629` | `-0.08%` | `+0.07%`, `-0.01%`, `-0.87%` | `-1.23%`, `-1.61%`, `-3.21%` |
| **800** | 1.00 | **`2.0347e-6`** | **`-1.627`** | `0.00%` | **`+0.21%`, `+0.11%`, `-0.76%`** | **`-1.12%`, `-1.52%`, `-3.13%`** |

*(Each excess is $100\times(\mathrm{NR} - \mathrm{linear})/\mathrm{NR}$ per unit $\nu$, extracted on the identical 24 SXS radii $[300,\dots,1200]\,M$.)*

### Table 5B — All 6 SXS Table I Full-GR Head-On Simulations vs $r_0=800M$ Linear Baseline

| SXS ID | $q$ | $D_0/M$ | `Lev3 N2` $u=400$ | `Lev3 N2` $p$ | `Lev2` vs `Lev3` | `Lev1` vs `Lev3` | `N4` vs `N2` ($u=400$) | Matched $N=2,3,4$ vs $r_0=800$ ($u=400$) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 3994 | 1 | 100 | `1.9459e-6` | `-1.719` | `+1.89%` | `-17.96%` | `+15.49%` | `+0.21%`, `+0.11%`, `-0.76%` |
| 3995 | 1 | 200 | `1.9310e-6` | `-1.760` | `+2.05%` | `-16.36%` | `+28.32%` | `-0.55%`, `+2.35%`, `+8.62%` |
| 3996 | 1 | 400 | `1.9778e-6` | `-1.830` | `-8.84%` | `-14.06%` | `+13.46%` | `+1.82%`, `-0.96%`, `-0.91%` |
| 3991 | 1 | 100 | `1.9504e-6` | `-1.702` | `+1.86%` | `-18.80%` | `+15.76%` | `+0.45%`, `+0.56%`, `-0.29%` |
| 3997 | 2 | 100 | `1.9200e-6` | `-1.812` | `-0.22%` | `-5.88%` | `+17.29%` | `-1.13%`, `-0.95%`, `-0.55%` |
| 3998 | 3 | 100 | `1.9119e-6` | `-1.784` | `-1.35%` | `-1.65%` | `+15.52%` | `-1.56%`, `-2.06%`, `-2.52%` |

*(For `3994`, `3995`, `3996` at $u=480$, matched $N=2,3,4$ excesses vs $r_0=800M$ are `(-1.12%, -1.52%, -3.13%)`, `(+1.38%, +2.49%, -5.21%)`, and `(-1.70%, -4.23%, -0.41%)`. The noise-free linear $r_0=800M$ baseline itself shifts from $N=2$ to $N=4$ by **`+10.62%`** at $u=300$, **`+16.62%`** at $u=400$ (`1.9417e-6 -> 2.2643e-6`), and **`+21.63%`** at $u=480$ (`1.1488e-6 -> 1.3973e-6`); `r0=400M` shifts by `+10.55%`, `+16.49%`, and `+21.43%`.)*

### Table 5C — Linear $\mathscr{I}^+$ Radial Extrapolation ($R_{\mathrm{obs}} = 5\text{k}\to 40\text{k}\,M$) and Downward Bias of $[300,1200]\,M$ Polynomial Fits

| Linear baseline & $u/M$ | $R=5\text{k}$ | $R=10\text{k}$ | $R=20\text{k}$ | $R=40\text{k}$ | $\mathscr{I}^+$ (`R2`, $10\text{k}\text{–}40\text{k}$) | Radial error (`R1/R2/R3/log`) | Combined error (incl. $r_0=400\to 800$) | `extrap_N2 / N3 / N4` bias vs $\mathscr{I}^+$ |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $r_0=800$, $u=300$ | `4.3320e-6` | `4.5792e-6` | `4.7107e-6` | `4.7786e-6` | **`4.8478e-6`** | `±0.058%` | `±0.75%` (`±3.62e-8`) | `-11.35%`, `-4.63%`, `-1.93%` |
| $r_0=800$, $u=400$ | `2.0347e-6` | `2.1867e-6` | `2.2689e-6` | `2.3117e-6` | **`2.3556e-6`** | `±0.095%` | `±1.11%` (`±2.61e-8`) | **`-17.57%`, `-8.26%`, `-3.88%`** |
| $r_0=800$, $u=480$ | `1.2486e-6` | `1.3592e-6` | `1.4199e-6` | `1.4517e-6` | **`1.4845e-6`** | `±0.130%` | `±1.51%` (`±2.24e-8`) | **`-22.61%`, `-11.60%`, `-5.87%`** |
| $r_0=400$, $u=400$ | `2.0212e-6` | `2.1683e-6` | `2.2472e-6` | `2.2879e-6` | **`2.3295e-6`** | `±0.077%` | — | `-16.95%`, `-7.61%`, `-3.26%` |
| $r_0=400$, $u=480$ | `1.2379e-6` | `1.3441e-6` | `1.4016e-6` | `1.4315e-6` | **`1.4621e-6`** | `±0.103%` | — | `-21.74%`, `-10.67%`, `-4.97%` |

*For NR, the public CaltechDATA SXS v3.0 records supply only the pre-extrapolated `Strain_N2/N3/N4/Outer` products (not the 24 finite-radius worldtubes), so we do **not** have a direct NR radial extrapolation to $\mathscr{I}^+$. Consequently, the sub-percent agreement in Table 5A compares **identically processed finite-radius polynomial fits ($R\in[300,1200]\,M$, $N=2,3,4$) and does not determine the news amplitude at $\mathscr{I}^+$**. Purely as a conditional estimate (assuming the linear $N=4$ truncation bias transfers identically to NR), dividing `3994 Lev3 N=4` by `r0=800 extrap_N4 / scri+` gives `2.3379e-6` at $u=400M$ and `1.4394e-6` at $u=480M$; this is **not** an independent NR extraction at $\mathscr{I}^+$.*

### Key Physical Conclusions
1. **Why `#7757` failed:** Starting zero-ID linear Zerilli at $r_0 = 100M$ produces a spurious `30.89–34.80%` (`u=400`) and `35.86–39.77%` (`u=480`) deficit purely from omitted earlier hereditary-tail radiation. Once $r_0 \ge 400\text{–}800M$, **identically extrapolated** ($R\in[300,1200]\,M$, $N=2,3,4$) full-GR `SXS:BBH:3994` agrees with linear Zerilli infall to `+0.21%, +0.11%, -0.76%` at $u=400$ and `-1.12%, -1.52%, -3.13%` at $u=480$.
2. **Why matching $r_0 = D_0$ is invalid (confirming `arXiv:2412.06887` Fig. 3 quantitatively):** Raising the NR initial separation $4\times$ ($D_0=100\to 400M$, `3994 -> 3996`) changes `Lev3 N=2` at $u=400$ by only **`+1.64%`**, whereas raising zero-ID linear $r_0 = 100\to 400M$ increases the amplitude by **`+43.87%`** ($N=2$) and **`+52.69%`** ($R=5000M$).
3. **Mass-ratio invariance (confirming `arXiv:2412.06887` p. 5 quantitatively):** Across $q=1,2,3$ (`3991, 3997, 3998`), mass-rescaled `Lev3 N=2` amplitudes at $u=400$ span only **`1.97%`**.
4. **Retraction of "noise amplification" for the `N=2 -> 4` shift:** We retract the earlier reading of the `+15.49%` (`3994`, $u=400$) / `+19.26%` ($u=480$) `N=2 -> 4` shift as noise amplification. Our **noise-free** linear baseline displays the exact same shift (`r0=800`: `+16.62%` at $u=400$, `+21.63%` at $u=480$; `r0=400`: `1.935e-6 -> 2.254e-6`, `+16.49%`), and its `N=2` value sits far below our finite-radius $R_{\mathrm{obs}}=20{,}000M$ (`2.247e-6`), $40{,}000M$ (`2.288e-6`), and $\mathscr{I}^+$ (`2.330e-6` for $r_0=400$, `2.356e-6 ± 1.11%` for $r_0=800$) values. The `N=2 -> 4` shift is therefore **primarily downward truncation bias of low-order $1/R$ polynomial extrapolation from $[300,1200]\,M$** (`N=2`: `-17.57%` at $u=400$, `-22.61%` at $u=480$; `N=4`: `-3.88%`, `-5.87%`). The $7.932\times$ $L^2$ Vandermonde noise amplification (Theorem 3) explains only **excess erratic spread** on coarse/short-window runs (`Lev1`, and `3995 N=4` which jumps `+28.32%` at $u=400$ and swings `+8.62%` at $u=400$ to `-5.21%` at $u=480$). Effective exponents $p(300..400)$ for $r_0=800$ linear (`-1.762, -1.644, -1.578` for $N=2,3,4$; $\mathscr{I}^+$: `-1.509`) closely track `3994` (`-1.719, -1.607, -1.553`) and `3996` (`-1.830, -1.738, -1.650`).
5. **What this adds beyond `arXiv:2412.06887`, and relation to its growing late-time mismatch:** Beyond the qualitative log-scale plots in `arXiv:2412.06887`, this work adds: (a) reproducible public-data tables across all 6 Table I runs, `Lev1/2/3`, and `N=2,3,4` via `src/extract_sxs.py` (exposing `3996` `Lev2 vs Lev3 = -8.84%` and `N=2 -> 4 = +13.5%` to `+28.3%`); (b) the `#7757` `r0=100M` diagnosis and closed-form truncation law $\Delta_{\mathrm{trunc}}^{\mathrm{news}}(Y)$; (c) direct linear $\mathscr{I}^+$ radial extrapolation (`5k..40k M`) with error bar quantifying the exact downward bias of $[300,1200]\,M$ polynomial fits; and (d) a sharp contrast with the **growing late-time mismatch** reported in `arXiv:2412.06887` p. 5 & Fig. 1. In `2412.06887` Fig. 1, the NR curves decay *more slowly* than their `RWZHyp` curve (visually, their perturbative curve falls to $p \approx -2.18$ and $R|\dot h_{20}|/\nu \approx 1.1\times 10^{-6}$ at $u=400M$, vs NR $p \approx -1.80$ to $-1.91$ and $\sim 1.9\times 10^{-6}$). By contrast, our identically extrapolated `r0=800M` zero-radiation-reaction Schwarzschild linear baseline yields $p(300..400) = -1.762$ ($p(350..450) = -1.828$) at $N=2$ — matching `3994` (`-1.719`, `-1.825`) — with excess `+0.21%` to `-0.76%` at $u=400M$ and **slightly negative** `-1.12%` to `-3.13%` at $u=480M$, so it **does not reproduce a growing positive (`NR > linear`) mismatch** in this window. Untested methodological differences between `2412.06887` Fig. 1 and our setup include: (i) `2412.06887` does not print the starting radius $r_0$ of its `RWZHyp` evolution (we did not inspect `RWZHyp` source code and do not claim what $r_0$ it used, noting only that its visual slope resembles our `r0=100M` run, $p=-2.104$ far / $-2.152$ `N=2`), (ii) `2412.06887` includes EOB radiation reaction and aligns by minimizing post-peak mismatch rather than aligning at peak news, and (iii) `2412.06887` compares `N=2` extrapolated NR to hyperboloidal $\mathscr{I}^+$ `RWZHyp` (note: that alone has the *opposite* sign, since `N=2` extrapolation sits *below* $\mathscr{I}^+$, as `2412.06887` Fig. 5 confirms).

---

## Dynamic Primary-Source Audit (`data/audit_report.json`)

Strictly separated into `13` `checked_by_calculation` entries (**`6` dynamically flagged**, zero hardcoded booleans) and `13` `manual_reading_only` entries:
- **`AUD-01` (FLAGGED):** `#7757` $r_0=100M$ excess (`+30.89%`) vs $r_0=800M$ (`+0.21%`) — `30.68` percentage-point truncation artifact.
- **`AUD-02` (FLAGGED):** NR $D_0=100\to 400M$ shift (`+1.64%`) vs zero-ID linear $r_0=100\to 400M$ jump (`+43.87%`, `26.74x` ratio).
- **`AUD-06` (FLAGGED):** `arXiv:2606.02146` p. 2 text claims `"a factor of 10^6"` at $\alpha=5$, whereas exact $e^{25/2} = 268{,}337.29$ (`3.727x` lower).
- **`AUD-09` (FLAGGED):** `SXS:BBH:3994 Lev3` `(N4 - N2)/N2 = +15.49%` at $u=400$ (`+19.26%` at $u=480$) vs noise-free linear `r0=800M` **`+16.62%`** (`+21.63%` at $u=480$). **Retracted prior "noise amplification" reading:** the shift is predominantly downward polynomial truncation bias from $[300,1200]\,M$; `7.932x` $L^2$ noise amplification accounts only for excess erratic spread on coarse/short-window runs (`Lev1`, `3995 N=4`).
- **`AUD-11` (FLAGGED):** Finite-$r_0$/finite-$t$ RW suppression deviates `17.91%` from leading $e^{-\alpha^2/2}$ at $\alpha=3$ due to $\mathcal{O}(\alpha^2\sigma^2/r_0^2)$ and $a_8 t^{-8}$ subleading terms.
- **`AUD-13` (FLAGGED):** Downward finite-radius polynomial truncation bias of $[300,1200]\,M$ fits vs linear $r_0=800M$ $\mathscr{I}^+$ (`(2.3556 ± 0.0261)e-6`, `±1.11%`): `N=2` sits **`-17.57%`** below $\mathscr{I}^+$ at $u=400M$ (`-22.61%` at $u=480M$), `N=4` sits **`-3.88%`** (`-5.87%` at $u=480M$). Matched-order agreement does not determine the news at $\mathscr{I}^+$.
- Unflagged exact checks: `AUD-03` ($u_{\mathrm{con}} = R_{\mathrm{out}} - 2400$), `AUD-04` ($\nu_c = 0.176246$ vs `0.176`), `AUD-05` ($a_8/a_7$ ratio `0.179487` vs `0.18` at $t=1300$), `AUD-07` ($|\mathcal{K}(0.6)|/|\mathcal{K}(0)| = 1.84664$ vs `1.85`), `AUD-08` (DRPP 1971 $E_{\mathrm{rad}}/\mu^2 = 0.009193$ vs `0.0092`), `AUD-10` (`arXiv:2511.21898` $-5.92$ vs $-6.0$), `AUD-12` (`3994` $x\to z$ alignment residual `2.76e-5`).

## Honest Limitations
1. Strictly a **partial result**: full-GR eccentric and spinning comparable-mass BBH tails, CCE initial-data control, and asymptotic isolation of nonlinear sourced tails ($u \gg 10^3 M$) remain open.
2. No direct NR radial extrapolation to $\mathscr{I}^+$ is possible from the public CaltechDATA SXS v3.0 files (only pre-extrapolated `N=2,3,4` and `Outer` are provided, not the 24 raw finite-radius worldtubes). The sub-percent agreement in Table 5A compares identically processed finite-radius polynomial fits ($R\in[300,1200]\,M$) and does **not** determine the NR news amplitude at $\mathscr{I}^+$.
3. No continuum limit is inferred for SXS NR; `Lev2` vs `Lev3` reaches `-8.84%` in `3996` at $u=400$.
4. Linear `r_0 = 600, 800 M` ran at $h=1.0M$ (vs $h=0.5M$ for $r_0 \le 400M$); grid-refinement check at $r_0=400M$ shows `0.008%` (`u=400`) and `0.006%` (`u=480`) difference between $h=1.0$ and $0.5$.
5. The `r_0 -> oo` linear Zerilli baseline uses a test-particle Schwarzschild background ($M=1, E=1$, zero radiation reaction); finite-$r_0$ truncation ($400\to 800M$) dominates the linear $\mathscr{I}^+$ error bar (`±1.11%` at $u=400M$, `±1.51%` at $u=480M$ vs `±0.095%`/`±0.13%` radial-model spread). Slightly negative matched `N=2,3,4` excesses at $u=480$ (`-1.1%` to `-3.1%`) do **not** isolate a positive nonlinear tail excess in this window.
