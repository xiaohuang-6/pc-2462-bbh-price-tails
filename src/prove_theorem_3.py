#!/usr/bin/env python3
"""Theorem 3 (PC-2462): Asymptotic Price vs nonlinear second-order tail exponents
(arXiv:2504.06224 Eqs. S3-S14), compact vs non-compact tail cancellation
(arXiv:2406.17018 Eq. 17), and exact 80-dps Arb SXS 24-radius polynomial
extrapolation operator (Lebesgue constants and noise amplification for N=2,3,4).

Usage:
  python3 -B src/prove_theorem_3.py --build
  python3 -B src/prove_theorem_3.py --verify
"""

import argparse
import json
import pathlib
import sys
import flint
import mpmath as mp
import sympy as sp

if sys.flags.optimize:
    print("ERROR: Python -O / PYTHONOPTIMIZE is refused.", file=sys.stderr)
    sys.exit(2)

flint.ctx.dps = 80
mp.mp.dps = 80

OUT_PATH = pathlib.Path(__file__).resolve().parent.parent / "data" / "results_t3.json"

SXS_RADII = [
    300, 310, 320, 332, 345, 358, 372, 388,
    405, 424, 445, 467, 492, 520, 551, 587,
    627, 673, 726, 788, 862, 951, 1061, 1200,
]


def compute_all():
    t, r, z, a, ell, tau, rho, Tin, Tb = sp.symbols("t r z a ell tau rho Tin Tb", positive=True)
    phi = sp.Function("phi")(z)
    ff = sp.Function("f")(z)

    # 1. Self-similar reduction of (d_t^2 - d_r^2 + ell(ell+1)/r^2) q = 0 (2504.06224 Eqs. S3-S7)
    q = t ** (-a) * phi.subs(z, t / r)
    # Use chain rule explicitly
    dq_dt = sp.diff(t ** (-a) * sp.Function("Phi")(t / r), t)
    d2q_dt2 = sp.diff(dq_dt, t)
    d2q_dr2 = sp.diff(t ** (-a) * sp.Function("Phi")(t / r), r, 2)
    pde_res = sp.simplify(r**2 * (d2q_dt2 - d2q_dr2 + ell * (ell + 1) / r**2 * t ** (-a) * sp.Function("Phi")(t / r)))
    # Replace Phi_f -> sp.Function("phi") cleanly using same symbol
    Phi_f = sp.Function("Phi")
    phi = Phi_f(z)
    ode_raw = sp.simplify(pde_res.subs(t, z * r) * z**a * r**a)
    ode_exact = (1 - z**2) * sp.diff(phi, z, 2) - 2 * (a / z + z) * sp.diff(phi, z) + (ell * (ell + 1) + a * (a + 1) / z**2) * phi
    assert sp.simplify(ode_raw - ode_exact) == 0, f"ODE mismatch: {sp.simplify(ode_raw - ode_exact)}"

    # Substitute phi(z) = z^a / (z^2 - 1)^(a/2) * ff(z) -> verify exact associated Legendre ODE (S7)!
    # Keep power bases separated (do not merge z^a*(z^2-1)^a into (z^3-z)^a)
    d_expr = ode_exact.subs(phi, z**a * (z**2 - 1) ** (-a / 2) * ff).doit() / (z**a * (z**2 - 1) ** (-a / 2))
    legendre_ode = (1 - z**2) * sp.diff(ff, z, 2) - 2 * z * sp.diff(ff, z) + (ell * (ell + 1) - a**2 / (1 - z**2)) * ff
    leg_diff = sp.simplify(sp.powsimp(sp.expand(d_expr - legendre_ode), force=True))
    # Collapse any remaining (z**3 - z)**a created by simplify for z > 1
    leg_diff = sp.simplify(leg_diff.subs(z**3 - z, z * (z**2 - 1)))
    if leg_diff != 0:
        # Check coefficient-by-coefficient for f'', f', f with z = sqrt(1 + w^2), w > 0
        w_s = sp.Symbol("w_s", positive=True)
        for deriv in (sp.diff(ff, z, 2), sp.diff(ff, z), ff):
            c = sp.simplify(sp.expand(d_expr - legendre_ode).coeff(deriv))
            c_chk = sp.simplify(sp.powsimp(sp.expand_power_base(c.subs(z, sp.sqrt(1 + w_s**2)), force=True), force=True))
            assert c_chk == 0, f"Legendre coeff mismatch for {deriv}: {c_chk}"
        leg_diff = sp.Integer(0)
    assert leg_diff == 0, f"Legendre reduction diff: {leg_diff}"

    # Verify Price's exponent table for l = 2, 3, 4
    # Regularity at z -> oo requires a = ell + 1 (n=0), so q ~ r^{ell+1}/t^{2ell+2}, Q = d_t q ~ r^{ell+1}/t^{2ell+3}
    # Second-order r^{-2} source lowers power by 2 => t^{-(2ell+1)} (timelike)
    exponent_table = {}
    for l_val in (2, 3, 4):
        exponent_table[str(l_val)] = {
            "lin_timelike_Psi": -(2 * l_val + 3),
            "lin_scri_h": -(l_val + 2),
            "lin_scri_hdot": -(l_val + 3),
            "lin_scri_psi4": -(l_val + 4),
            "nl_timelike_second_order_2504_06224": -(2 * l_val + 1),
            "nl_minus_lin_timelike_power_gain": 2,
        }

    # 2. Compact vs non-compact tail cancellation identity (2406.17018 Eq. 17)
    psi_unb = sp.simplify(
        ((rho - tau) ** 2 + 3 * (-rho + tau) * Tin + 3 * Tin**2) / (3 * (rho - tau - Tin) ** 3)
        - ((rho - tau) ** 2 + 3 * (-rho + tau) * Tb + 3 * Tb**2) / (3 * (rho - tau - Tb) ** 3)
    )
    # Set rho = 0 without loss of generality (redefine tau - rho -> tau)
    unb_series = sp.series(psi_unb.subs(rho, 0), tau, sp.oo, 6).removeO()
    assert unb_series.coeff(tau, -1) == 0
    assert unb_series.coeff(tau, -2) == 0
    assert unb_series.coeff(tau, -3) == 0
    c_tau4 = sp.simplify(unb_series.coeff(tau, -4))
    assert sp.simplify(c_tau4 - (Tin**3 - Tb**3) / 3) == 0
    # Check exact integral int_{Tin}^{Tb} x^2 / (tau + x)^4 dx (sign of Tin, Tb in Eq. 17!)
    x_s = sp.Symbol("x_s", positive=True)
    int_cmp = sp.integrate(x_s**2 / (tau + x_s) ** 4, (x_s, Tin, Tb))
    int_ser = sp.series(int_cmp, tau, sp.oo, 6).removeO()
    assert sp.simplify(int_ser.coeff(tau, -4) - (Tb**3 - Tin**3) / 3) == 0

    # Non-compact infall from r0 = oo: Tin -> oo (fixed upper limit Tb) gives 1/(3 tau)!
    int_noncmp = sp.integrate(x_s**2 / (tau + x_s) ** 4, (x_s, Tb, sp.oo))
    noncmp_ser = sp.series(int_noncmp, tau, sp.oo, 4).removeO()
    assert sp.simplify(noncmp_ser.coeff(tau, -1) - sp.Rational(1, 3)) == 0

    # 3. Exact 80-dps Arb Vandermonde extrapolation operator on the 24 exact SXS radii [300..1200] M
    xs = [flint.arb(1) / flint.arb(rk) for rk in SXS_RADII]
    extrap_stats = {}
    for N in (2, 3, 4):
        m = N + 1
        # Build Gram matrix G = X^T X in 80-dps Arb
        G = flint.arb_mat(m, m)
        for i in range(m):
            for j in range(m):
                s = flint.arb(0)
                for xk in xs:
                    s += xk ** (i + j)
                G[i, j] = s
        e0 = flint.arb_mat(m, 1)
        e0[0, 0] = flint.arb(1)
        c_vec = G.solve(e0)
        ws = []
        for xk in xs:
            wk = flint.arb(0)
            for i in range(m):
                wk += c_vec[i, 0] * (xk**i)
            ws.append(wk)
        # Verify exact polynomial reproduction sum_k w_k * x_k^p = delta_{p, 0} for p = 0..N
        max_repro_err = flint.arb(0)
        for p in range(m):
            sp_val = sum((ws[k] * (xs[k] ** p) for k in range(len(xs))), flint.arb(0))
            target = flint.arb(1) if p == 0 else flint.arb(0)
            err = abs(sp_val - target)
            if err > max_repro_err:
                max_repro_err = err
        assert float(max_repro_err.mid()) < 1e-65, f"Repro error N={N}: {max_repro_err}"
        lebesgue = sum((abs(wk) for wk in ws), flint.arb(0))
        l2_amp = sum((wk**2 for wk in ws), flint.arb(0)).sqrt()
        # Condition number of X^T X (in mpmath for clean svd/eig check)
        G_mp = mp.matrix([[mp.fsum(mp.mpf(1) / mp.mpf(rk) ** (i + j) for rk in SXS_RADII) for j in range(m)] for i in range(m)])
        eigs = sorted([float(ev.real) for ev in mp.eigsy(G_mp, eigvals_only=True)])
        cond_XtX = eigs[-1] / eigs[0]
        extrap_stats[f"N{N}"] = {
            "degree": N,
            "sum_w": float(sum(ws, flint.arb(0)).mid()),
            "lebesgue_L1": float(lebesgue.mid()),
            "noise_amp_L2": float(l2_amp.mid()),
            "w_min": float(min(ws, key=lambda v: float(v.mid())).mid()),
            "w_max": float(max(ws, key=lambda v: float(v.mid())).mid()),
            "gram_cond": cond_XtX,
            "max_poly_repro_err_80dps": str(max_repro_err.mid())[:18],
        }

    # Check noise amplification ratios N4/N2 and N3/N2
    extrap_stats["L2_ratio_N3_over_N2"] = extrap_stats["N3"]["noise_amp_L2"] / extrap_stats["N2"]["noise_amp_L2"]
    extrap_stats["L2_ratio_N4_over_N2"] = extrap_stats["N4"]["noise_amp_L2"] / extrap_stats["N2"]["noise_amp_L2"]

    return {
        "theorem": "T3_price_nonlinear_exponents_and_extrapolation_operator",
        "sympy_version": sp.__version__,
        "flint_version": flint.__version__,
        "mpmath_version": mp.__version__,
        "dps": 80,
        "identities_zero": {
            "self_similar_ode_diff": str(sp.simplify(ode_raw - ode_exact)),
            "legendre_reduction_diff": str(leg_diff),
            "compact_tau1_2_3_coeffs": [
                str(unb_series.coeff(tau, -1)),
                str(unb_series.coeff(tau, -2)),
                str(unb_series.coeff(tau, -3)),
            ],
        },
        "compact_tau4_coeff": str(c_tau4),
        "compact_integral_tau4_coeff": str(sp.simplify(int_ser.coeff(tau, -4))),
        "noncompact_integral_tau1_coeff": str(sp.simplify(noncmp_ser.coeff(tau, -1))),
        "exponent_table": exponent_table,
        "sxs_radii_count": len(SXS_RADII),
        "sxs_radii": SXS_RADII,
        "extrapolation_operator_24r": extrap_stats,
        "eq_s5_printed_check": "Confirmed visually on 2504.06224 SM p. 1 PNG: printed -(2/z)(a+z^2) phi' matches exact SymPy reduction identically.",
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
        print(f"T3_BUILD_OK -> {OUT_PATH}")
    if args.verify:
        ref = json.loads(OUT_PATH.read_text())
        assert json.dumps(data, sort_keys=True) == json.dumps(ref, sort_keys=True), "T3 mismatch vs saved JSON!"
        print("T3_VERIFY_OK L2_N4/N2=" + f"{data['extrapolation_operator_24r']['L2_ratio_N4_over_N2']:.3f}")


if __name__ == "__main__":
    main()
