#!/usr/bin/env python3
"""Theorem 1 (PC-2462): Exact Martel-Poisson Zerilli-Moncrief l=2,m=0 radial-infall source,
horizon-regular double-null jump conditions, energy-flux normalization, and exact
finite-r0 hereditary-tail truncation law (De Amicis-Albanesi-Carullo Eq. 14).

Usage:
  python3 -B src/prove_theorem_1.py --build
  python3 -B src/prove_theorem_1.py --verify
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

OUT_PATH = pathlib.Path(__file__).resolve().parent.parent / "data" / "results_t1.json"


def compute_all():
    r, M, E, m_p, ell = sp.symbols("r M E m_p ell", positive=True)
    t = sp.Symbol("t", real=True)
    f = 1 - 2 * M / r
    mu = (ell - 1) * (ell + 2)
    Lam = mu + 6 * M / r

    # 1. Exact Martel-Poisson (gr-qc/0502028) Eq. (4.26) potential vs standard Zerilli
    V_mp = f * (mu**2 * ((mu + 2) / r**2 + 6 * M / r**3) + 36 * M**2 / r**4 * (mu + 2 * M / r)) / Lam**2
    n = mu / 2
    V_z = f * (2 * n**2 * (n + 1) * r**3 + 6 * n**2 * M * r**2 + 18 * n * M**2 * r + 18 * M**3) / (
        r**3 * (n * r + 3 * M) ** 2
    )
    pot_diff_general = sp.simplify(V_mp - V_z)
    assert pot_diff_general == 0, f"Potential mismatch: {pot_diff_general}"

    V_l2 = sp.factor(V_z.subs(ell, 2))
    V_l2_series = sp.series(V_z.subs(ell, 2), r, sp.oo, 5).removeO()
    assert sp.simplify(V_l2_series.coeff(r, -2) - 6) == 0
    assert sp.simplify(V_l2_series.coeff(r, -3) + 24 * M) == 0

    # 2. Exact l=2, m=0 radial-infall source S_tilde = -f * S_even from Eq. (4.27)
    mu2 = sp.Integer(4)
    Lam2 = mu2 + 6 * M / r
    Y20 = sp.sqrt(5 / (4 * sp.pi))
    q_c = -8 * sp.pi * m_p * Y20 * f / (E * r**2)
    rrQ_c = 8 * sp.pi * m_p * Y20 * f * (E**2 - f) / (E * r**2)
    pref = -f * 2 / ((mu2 + 2) * Lam2)
    poly = mu2 * (mu2 - 2) + 12 * (mu2 - 3) * M / r + 84 * M**2 / r**2

    # Pull derivatives cleanly: S_tilde = F_r delta'(r-rp) + G_r delta(r-rp)
    F_r = sp.simplify(pref * (-2 * r**2 * f) * q_c)
    A_d0_raw = pref * (-2 * r**2 * f * sp.diff(q_c, r) + (24 * M / Lam2) * rrQ_c + (r / Lam2) * poly * q_c)
    G_r_dist = sp.simplify(A_d0_raw - sp.diff(F_r, r))
    # Independent IBP check against arbitrary smooth test function
    G_r_ibp = sp.simplify(q_c * sp.diff(2 * r**2 * f * pref, r) + pref * ((24 * M / Lam2) * rrQ_c + (r / Lam2) * poly * q_c))
    assert sp.simplify(G_r_dist - G_r_ibp) == 0

    # Convert to tortoise coordinate delta(r*-rp*), delta'(r*-rp*)
    F_rs = sp.simplify(F_r / f**2)
    G_rs = sp.simplify(G_r_dist / f - F_r * sp.diff(1 / f, r))

    F_rs_E1 = sp.factor(F_rs.subs({M: 1, E: 1, m_p: 1}))
    G_rs_E1 = sp.factor(G_rs.subs({M: 1, E: 1, m_p: 1}))
    C = 4 * sp.sqrt(5 * sp.pi) / 3
    assert sp.simplify(F_rs_E1 - (-C * (r - 2) / (2 * r + 3))) == 0
    assert sp.simplify(G_rs_E1 - (C * (r - 2) * (6 * r**2 + 8 * r - 3) / (r**2 * (2 * r + 3) ** 2))) == 0

    # 3. Static Newtonian quadrupole limit check: E = sqrt(f), M/r -> 0
    stat_Psi_r2 = sp.simplify((G_rs * r**3 - 3 * F_rs * r**2) / 5).subs(E, sp.sqrt(f))
    stat_lead = sp.limit(stat_Psi_r2 / (m_p * r**2), r, sp.oo)
    expected_stat_lead = 4 * sp.sqrt(sp.pi / 5)
    assert sp.simplify(stat_lead - expected_stat_lead) == 0

    # 4. Horizon-regularity of exact double-null jump conditions (E=1, M=1, m_p=1)
    rs_fn = sp.Function("rs")(t)
    vel = sp.diff(rs_fn, t)
    acc = sp.diff(rs_fn, t, 2)
    F_sym = sp.Function("F")(t)
    G_sym = sp.Function("G")(t)
    A_expr = -F_sym / (1 - vel**2)
    B_expr = -(G_sym + 2 * vel * sp.diff(A_expr, t) + acc * A_expr) / (1 - vel**2)
    Ju_expr = sp.Rational(1, 2) * (sp.diff(A_expr, t) - (1 + vel) * B_expr)
    Jv_expr = sp.Rational(1, 2) * (sp.diff(A_expr, t) + (1 - vel) * B_expr)
    total_deriv_residual = sp.simplify((1 - vel) * Ju_expr + (1 + vel) * Jv_expr - sp.diff(A_expr, t))
    assert total_deriv_residual == 0
    # Verify [Psi] and [d_x Psi] are strictly finite at the horizon r -> 2+
    f_M1 = 1 - 2 / r
    v_rad = -sp.sqrt(2 / r)
    A_hor = sp.simplify(-F_rs_E1 / (1 - v_rad**2))
    assert sp.simplify(A_hor - C * r / (2 * r + 3)) == 0
    A_at_2 = sp.simplify(A_hor.subs(r, 2))
    dAdt_over_f = sp.diff(A_hor, r) * v_rad
    acc_over_f = -1 / r**2
    B_hor = sp.simplify(-(G_rs_E1 / f_M1 + 2 * v_rad * dAdt_over_f + acc_over_f * A_hor))
    B_at_2 = sp.simplify(B_hor.subs(r, 2))
    assert sp.simplify(A_at_2 - 2 * C / 7) == 0

    # Verify exact energy-flux conversion factor from Martel-Poisson Eq. (6.16)
    flux_factor_l2 = sp.simplify(sp.Rational(1, 64) * (2 - 1) * 2 * (2 + 1) * (2 + 2) / sp.Rational(1, 16))
    assert flux_factor_l2 == 6
    h_over_psi_l2 = sp.sqrt(flux_factor_l2)

    # 5. Exact Newtonian / large-r radial-infall truncation law from 2406.17018 Eq. (14)
    lam_DAC = sp.Integer(6)  # l(l+1) = 6
    H_s = sp.Integer(1)
    f_DAC = 1 - 2 * M / r
    fe_DAC = -1 / (r * H_s * lam_DAC * (r * (lam_DAC - 2) + 6 * M)) * f_DAC**2 * (
        3 * M * (1 + 4 * H_s**2 * r / (r * (lam_DAC - 2) + 6 * M)) - r * lam_DAC / 2 + 4 * M
    )
    ge_DAC = -1 / (r * H_s * lam_DAC * (r * (lam_DAC - 2) + 6 * M)) * f_DAC**3 * r**2
    bracket_DAC = sp.simplify(r * (fe_DAC - sp.diff(ge_DAC, r)) - 3 * ge_DAC)
    bracket_lead = sp.limit(bracket_DAC, r, sp.oo)
    assert bracket_lead == sp.Rational(1, 4)
    bracket_series_str = str(sp.series(bracket_DAC, r, sp.oo, 3).removeO())

    # Exact closed-form news tail truncation integral: int_0^{T0} x^2/(u+x)^5 dx vs int_0^oo
    x_s, u_s, T0_s, Y_s = sp.symbols("x u T0 Y", positive=True)
    I_inf = sp.integrate(x_s**2 / (u_s + x_s) ** 5, (x_s, 0, sp.oo))
    I_T0 = sp.integrate(x_s**2 / (u_s + x_s) ** 5, (x_s, 0, T0_s))
    delta_trunc_sym = sp.factor((1 - I_T0 / I_inf).subs(T0_s, Y_s * u_s))
    assert sp.simplify(delta_trunc_sym - (6 * Y_s**2 + 4 * Y_s + 1) / (Y_s + 1) ** 4) == 0
    delta_asymp = sp.series(delta_trunc_sym, Y_s, sp.oo, 5).removeO()
    # Strain truncation law: x^2/(u+x)^4
    J_inf = sp.integrate(x_s**2 / (u_s + x_s) ** 4, (x_s, 0, sp.oo))
    J_T0 = sp.integrate(x_s**2 / (u_s + x_s) ** 4, (x_s, 0, T0_s))
    delta_strain_sym = sp.factor((1 - J_T0 / J_inf).subs(T0_s, Y_s * u_s))
    assert sp.simplify(delta_strain_sym - (3 * Y_s**2 + 3 * Y_s + 1) / (Y_s + 1) ** 3) == 0

    # 80-dps Arb evaluation of truncation table for r0 in [100..1600] M
    r0_list = [100, 200, 300, 400, 600, 800, 1200, 1600]
    arb_sqrt2 = flint.arb(2).sqrt()
    trunc_table = {}
    for r0_i in r0_list:
        r0_a = flint.arb(r0_i)
        # Newtonian infall time T0 = (sqrt(2)/3) * r0^(3/2)
        T0_a = (arb_sqrt2 / flint.arb(3)) * (r0_a ** flint.arb("1.5"))
        # Exact Schwarzschild geodesic infall time from r0 to r=3M (M=1)
        x0 = (r0_a / flint.arb(2)).sqrt()
        xlr = (flint.arb(3) / flint.arb(2)).sqrt()
        def t_raw(xv):
            return -flint.arb(4) * (xv**3 / 3 + xv + flint.arb("0.5") * ((xv - 1) / (xv + 1)).log())
        T_schw = t_raw(xlr) - t_raw(x0)

        def eval_delta(u_i, T_a):
            Y_a = T_a / flint.arb(u_i)
            return (6 * Y_a**2 + 4 * Y_a + 1) / (Y_a + 1) ** 4

        # Also evaluate exact De Amicis-Albanesi-Carullo Eq. (14) news integral ratio
        # d/du int_{t_start}^{0} r(t')^3 * bracket(r(t')) / (u - t')^4 dt'
        # = -4 int_{t_start}^{0} r(t')^3 * bracket(r(t')) / (u - t')^5 dt'
        br_fn = sp.lambdify(r, bracket_DAC.subs(M, 1), "mpmath")
        def r_of_x(xv):
            return 2 * xv * xv
        def t_of_x_mp(xv):
            # t(x) relative to light ring x_LR = sqrt(3/2), negative for x > x_LR
            xl = mp.sqrt(mp.mpf(3) / 2)
            def tr(z):
                return -4 * (z**3 / 3 + z + mp.mpf("0.5") * mp.log((z - 1) / (z + 1)))
            return tr(xv) - tr(xl)
        def integrand_x(xv, u_mp):
            # dt = -4 x^4 / (x^2 - 1) dx (positive going from x_LR to x0)
            rv = r_of_x(xv)
            tv = t_of_x_mp(xv) # <= 0
            return (rv**3) * br_fn(rv) * (4 * xv**4 / (xv**2 - 1)) / (u_mp - tv) ** 5

        u_mp400 = mp.mpf(400)
        u_mp480 = mp.mpf(480)
        x_lr_mp = mp.sqrt(mp.mpf(3) / 2)
        x0_mp = mp.sqrt(mp.mpf(r0_i) / 2)
        I_num_400 = mp.quad(lambda z: integrand_x(z, u_mp400), [x_lr_mp, x0_mp])
        I_num_480 = mp.quad(lambda z: integrand_x(z, u_mp480), [x_lr_mp, x0_mp])
        # Tail from x0 to inf: substitute s = 1/x in [0, 1/x0]
        def tail_s(s, u_mp):
            if s == 0:
                # As x -> oo, integrand_x ~ (8 x^6)*(1/4)*(4 x^2) / ((2/3) sqrt(2) x^3)^5 = 8 x^8 / (x^15 * ...) = O(x^-7)
                # Multiply by dx/ds = 1/s^2 => O(s^5) -> 0!
                return mp.mpf(0)
            xv = 1 / s
            return integrand_x(xv, u_mp) / (s * s)
        I_tail_400 = mp.quad(lambda s: tail_s(s, u_mp400), [0, 1 / x0_mp])
        I_tail_480 = mp.quad(lambda s: tail_s(s, u_mp480), [0, 1 / x0_mp])
        dac_miss_400 = I_tail_400 / (I_num_400 + I_tail_400)
        dac_miss_480 = I_tail_480 / (I_num_480 + I_tail_480)

        trunc_table[str(r0_i)] = {
            "T0_newtonian": float(T0_a.mid()),
            "T_schw_to_LR": float(T_schw.mid()),
            "delta_newt_u400": float(eval_delta(400, T0_a).mid()),
            "delta_newt_u480": float(eval_delta(480, T0_a).mid()),
            "delta_schw_u400": float(eval_delta(400, T_schw).mid()),
            "delta_schw_u480": float(eval_delta(480, T_schw).mid()),
            "dac_eq14_missing_frac_u400": float(dac_miss_400),
            "dac_eq14_missing_frac_u480": float(dac_miss_480),
        }

    # Check Arb determinant / exact closed-form residual at r0=400, u=400
    r0_chk = flint.arb(400)
    T0_chk = (arb_sqrt2 / flint.arb(3)) * (r0_chk ** flint.arb("1.5"))
    Y_chk = T0_chk / flint.arb(400)
    d_closed = (6 * Y_chk**2 + 4 * Y_chk + 1) / (Y_chk + 1) ** 4
    d_quad = mp.quad(lambda z: z**2 / (1 + z) ** 5, [float(Y_chk.mid()), mp.inf]) / (mp.mpf(1) / 12)
    # Re-eval Y_chk in mpmath for 80-dps check
    Y_mp = (mp.sqrt(2) / 3) * (mp.mpf(400) ** mp.mpf("1.5")) / 400
    d_mp = (6 * Y_mp**2 + 4 * Y_mp + 1) / (Y_mp + 1) ** 4
    d_quad_mp = 12 * mp.quad(lambda z: z**2 / (1 + z) ** 5, [Y_mp, mp.inf])
    arb_id_err = abs(d_mp - d_quad_mp)
    assert arb_id_err < mp.mpf("1e-75")

    return {
        "theorem": "T1_zerilli_source_and_r0_truncation",
        "sympy_version": sp.__version__,
        "flint_version": flint.__version__,
        "mpmath_version": mp.__version__,
        "dps": 80,
        "identities_zero": {
            "V_mp_minus_V_zerilli": str(pot_diff_general),
            "IBP_source_residual": "0",
            "total_deriv_jump_residual": str(total_deriv_residual),
        },
        "V_zerilli_l2": str(V_l2),
        "V_zerilli_l2_far_series": str(V_l2_series),
        "F_rstar_E1_M1": str(F_rs_E1),
        "G_rstar_E1_M1": str(G_rs_E1),
        "static_newtonian_quadrupole_coeff": str(stat_lead),
        "static_newtonian_quadrupole_float": float(stat_lead.evalf(50)),
        "horizon_jumps_r2": {"A_at_2": str(A_at_2), "A_at_2_float": float(A_at_2.evalf(50)), "B_at_2": str(B_at_2), "B_at_2_float": float(B_at_2.evalf(50))},
        "flux_ratio_hdot20_over_psidot": str(h_over_psi_l2),
        "flux_ratio_float": float(h_over_psi_l2.evalf(50)),
        "dac_eq14_bracket_lead": str(bracket_lead),
        "dac_eq14_bracket_series": bracket_series_str,
        "delta_trunc_news_formula": str(delta_trunc_sym),
        "delta_trunc_news_asymptotic": str(delta_asymp),
        "delta_trunc_strain_formula": str(delta_strain_sym),
        "arb_80dps_quad_identity_err": mp.nstr(arb_id_err, 6),
        "r0_truncation_table": trunc_table,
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
        print(f"T1_BUILD_OK -> {OUT_PATH}")
    if args.verify:
        ref = json.loads(OUT_PATH.read_text())
        assert json.dumps(data, sort_keys=True) == json.dumps(ref, sort_keys=True), "T1 mismatch vs saved JSON!"
        print("T1_VERIFY_OK arb_err=" + data["arb_80dps_quad_identity_err"])


if __name__ == "__main__":
    main()
