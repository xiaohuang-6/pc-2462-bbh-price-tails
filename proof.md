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
   This directly explains why high-order extrapolation amplifies coarse-resolution (`Lev1`) and short-window (`3995` $N=4$) numerical noise.

---

## Theorem 4 — Zero-Dependency ISO C++17 Double-Null Zerilli Solver and Time-Domain Regge–Wheeler Cross-Check

*Code:* `src/zerilli_solver.cpp` (`g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`, deterministic replay verified byte-identical) $\to$ `data/zerilli_results.json`.

- **Independent validations:**
  - Flat-space static quadrupole ($V=6/r^2$, $r_p=100M$, $R_{\mathrm{obs}}=1200M$): relative error **`0.002455`** (`0.25%`).
  - Davis–Ruffini–Press–Price (1971) $\ell=2$ radiated energy ($E_{\mathrm{rad}}/\mu^2 \approx 9.2\times 10^{-3}$): **`9.236e-3`** ($r_0=100, h=0.5$), **`9.193e-3`** ($r_0=400, h=0.5$), **`9.158e-3`** ($r_0=800, h=1.0$).
  - Grid convergence ($r_0=100$, $h=1.0 \to 0.5 \to 0.25$, $R_{\mathrm{obs}}=5000M$): `u=400` differs by **`0.31%`** (`h=0.5` vs `0.25`) and `0.13%` (`h=1.0` vs `0.25`); at $r_0=400$, `h=1.0` vs `0.5` differs by **`0.008%`** at `u=400` and `0.006%` at `u=480`.
- **Two-parameter convergence ($r_0 \to \infty$ and $R_{\mathrm{obs}} \to \infty$):**
  - At $R_{\mathrm{obs}} = 5000M$, `r0 = 100 -> 200 -> 300 -> 400 -> 600 -> 800 M` converges rapidly: deficit vs $r_0 = 800M$ at $u=400$ drops **`+34.94%` $\to$ `+6.63%` $\to$ `+1.89%` $\to$ `+0.67%` $\to$ `-0.08%` $\to$ `0.00%`** (and at $u=480$, $r_0=600$ vs $800$ differs by `-0.03%`).
  - At $r_0 = 400M$ ($h=0.5$), moving $R_{\mathrm{obs}}$ outward reveals classical $1/R_{\mathrm{obs}}$ finite-radius quenching:
    - $R_{\mathrm{obs}} = 5{,}000M$: $u=400$: `2.021e-6`, $u=480$: `1.238e-6`, $p(300..400) = -1.632$.
    - $R_{\mathrm{obs}} = 10{,}000M$: $u=400$: `2.168e-6` (`+6.79%` rel. to 10k), $u=480$: `1.344e-6` (`+7.90%`), $p = -1.578$.
    - $R_{\mathrm{obs}} = 20{,}000M$: $u=400$: `2.247e-6` (`+3.51%` rel. to 20k), $u=480$: `1.402e-6` (`+4.10%`), $p = -1.550$.
- **Time-domain Regge–Wheeler test of `arXiv:2606.02146`:** On a causally disconnected grid ($x \in [-500, 1200]M$, $dx=0.25M$, $dt=0.125M$, $r_0 = r_{\mathrm{obs}} = 80M$, $\sigma = 6M$, $t \in [380, 440]M$), normalized late-time tail amplitudes $A_7(\alpha)/A_7(0)$ give `1.0000` ($\alpha=0$), `0.5946` ($\alpha=1$, `1.97%` vs $e^{-1/2}=0.6065$), `0.1247` ($\alpha=2$, `7.87%` vs $e^{-2}=0.1353$), `0.00912` ($\alpha=3$, `17.9%` vs $e^{-9/2}=0.01111$), and `2.405e-4` ($\alpha=4$, `28.3%` vs $e^{-8}=3.355\times 10^{-4}$ — **`4,158x` suppression**).

---

## Theorem 5 — Full-GR SXS Table I Comparison (`3991, 3994, 3995, 3996, 3997, 3998`) and Root-Cause Resolution of `#7757`

*Code:* `src/analyze_comparison.py` $\to$ `data/results_t5.json` (using `data/sxs_table1_summary.json`, decoded from public CaltechDATA RPDMB HDF5 files with exact Cayley–Klein Wigner-$D^{(\ell=2)}$ unrotation to the inertial frame; unitarity $<10^{-12}$, norm diff $<10^{-12}$, $x\to z$ alignment $|h_{20}|/\|h_2\| = 1.00000$ at peak and $2.76\times 10^{-5}$ relative difference vs full norm at $u=400$ for `3994 Lev3`).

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

*(For `3994`, `3995`, `3996` at $u=480$, matched $N=2,3,4$ excesses vs $r_0=800M$ are `(-1.12%, -1.52%, -3.13%)`, `(+1.38%, +2.49%, -5.21%)`, and `(-1.70%, -4.23%, -0.41%)`.)*

### Key Physical Conclusions
1. **Why `#7757` failed:** Starting zero-ID linear Zerilli at $r_0 = 100M$ produces a spurious `30.89–34.80%` (`u=400`) and `35.86–39.77%` (`u=480`) deficit purely from omitted earlier hereditary-tail radiation. Once $r_0 \ge 400\text{–}800M$, **full-GR `SXS:BBH:3994` agrees with linear Zerilli infall to `+0.21%, +0.11%, -0.76%` at $u=400$ and `-1.12%, -1.52%, -3.13%` at $u=480$ across all three orders $N=2,3,4$**.
2. **Why matching $r_0 = D_0$ is invalid:** Raising the NR initial separation $4\times$ ($D_0=100\to 400M$, `3994 -> 3996`) changes `Lev3 N=2` at $u=400$ by only **`+1.64%`**, whereas raising zero-ID linear $r_0 = 100\to 400M$ increases the amplitude by **`+43.87%`** ($N=2$) and **`+52.69%`** ($R=5000M$).
3. **Mass-ratio invariance:** Across $q=1,2,3$ (`3991, 3997, 3998`), mass-rescaled `Lev3 N=2` amplitudes at $u=400$ span only **`1.97%`**.
4. **Dominant systematic:** Polynomial extrapolation order $N=2\to 4$ shifts amplitudes by **`+13.5%` to `+28.3%`** at $u=400$ (with $7.932\times$ $L^2$ noise amplification), dominating both $D_0$ and $q$ variation. Notice that the $r_0$-converged linear `p(300..400)` (`-1.762` at $N=2$, `-1.644` at $N=3$, `-1.578` at $N=4$) closely tracks NR (`3994`: `-1.719, -1.607, -1.553`; `3996`: `-1.830, -1.738, -1.650`).

---

## Dynamic Primary-Source Audit (`data/audit_report.json`)

Strictly separated into `12` `checked_by_calculation` entries (**`5` dynamically flagged**, zero hardcoded booleans) and `13` `manual_reading_only` entries:
- **`AUD-01` (FLAGGED):** `#7757` $r_0=100M$ excess (`+30.89%`) vs $r_0=800M$ (`+0.21%`) — `30.68` percentage-point truncation artifact.
- **`AUD-02` (FLAGGED):** NR $D_0=100\to 400M$ shift (`+1.64%`) vs zero-ID linear $r_0=100\to 400M$ jump (`+43.87%`, `26.75x` ratio).
- **`AUD-06` (FLAGGED):** `arXiv:2606.02146` p. 2 text claims `"a factor of 10^6"` at $\alpha=5$, whereas exact $e^{25/2} = 268{,}337.29$ (`3.727x` lower).
- **`AUD-09` (FLAGGED):** `SXS:BBH:3994 Lev3` `|N4 - N2|/N2 = 15.49%` at $u=400$ (exceeding 10% threshold; `7.932x` noise amplification).
- **`AUD-11` (FLAGGED):** Finite-$r_0$/finite-$t$ RW suppression deviates `17.91%` from leading $e^{-\alpha^2/2}$ at $\alpha=3$ due to $\mathcal{O}(\alpha^2\sigma^2/r_0^2)$ and $a_8 t^{-8}$ subleading terms.
- Unflagged exact checks: `AUD-03` ($u_{\mathrm{con}} = R_{\mathrm{out}} - 2400$), `AUD-04` ($\nu_c = 0.176246$ vs `0.176`), `AUD-05` ($a_8/a_7$ ratio `0.179487` vs `0.18` at $t=1300$), `AUD-07` ($|\mathcal{K}(0.6)|/|\mathcal{K}(0)| = 1.84664$ vs `1.85`), `AUD-08` (DRPP 1971 $E_{\mathrm{rad}}/\mu^2 = 0.009193$ vs `0.0092`), `AUD-10` (`arXiv:2511.21898` $-5.92$ vs $-6.0$), `AUD-12` (`3994` $x\to z$ alignment residual `2.76e-5`).

## Honest Limitations
1. Strictly a **partial result**: full-GR eccentric and spinning comparable-mass BBH tails, CCE initial-data control, and asymptotic isolation of nonlinear sourced tails ($u \gg 10^3 M$) remain open.
2. No continuum limit is inferred for SXS NR; `Lev2` vs `Lev3` reaches `-8.84%` in `3996` at $u=400$.
3. Linear `r_0 = 600, 800 M` ran at $h=1.0M$ (vs $h=0.5M$ for $r_0 \le 400M$); grid-refinement check at $r_0=400M$ shows `0.008%` (`u=400`) and `0.006%` (`u=480`) difference between $h=1.0$ and $0.5$.
4. The `r_0 -> oo` linear Zerilli baseline uses a test-particle Schwarzschild background ($M=1, E=1$, zero radiation reaction) and slightly negative matched `N=2,3,4` excesses at $u=480$ (`-1.1%` to `-3.1%`) do **not** isolate a positive nonlinear tail excess in this window.
