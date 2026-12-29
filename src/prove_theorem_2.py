#!/usr/bin/env python3
"""Theorem 2 (PC-2462): Spectral suppression of ringdown tails (arXiv:2606.02146 Eqs. 1-12)
and Kerr prograde ISCO spin suppression (arXiv:2612.29348 Eqs. 4-5 & Table I).

Usage:
  python3 -B src/prove_theorem_2.py --build
  python3 -B src/prove_theorem_2.py --verify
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

OUT_PATH = pathlib.Path(__file__).resolve().parent.parent / "data" / "results_t2.json"

# Exact printed values from arXiv:2612.29348 Table I (p. 3)
YIN_TABLE_I = [
    ("0.0", "14.57"),
    ("0.1", "9.364"),
    ("0.2", "5.671"),
    ("0.3", "3.179"),
    ("0.4", "1.605"),
    ("0.5", "0.6979"),
    ("0.6", "0.2417"),
    ("0.7", "0.05669"),
    ("0.8", "5.978e-3"),
    ("0.9", "5.693e-5"),
]


def compute_all():
    x, r0, sigma, nu, omega, alpha, A, u = sp.symbols("x r0 sigma nu omega alpha A u", positive=True)
    x_r = sp.Symbol("x_r", real=True)
    omega_r = sp.Symbol("omega_r", positive=True)

    # 1. Exact spatial Fourier transform of Eq. (1) in arXiv:2606.02146
    # Integrand is even in z under cos(omega_r*z), so ft(-omega_r) == ft(omega_r).
    z = sp.Symbol("z", real=True)
    ft_shifted = sp.integrate(
        A * sp.exp(-z**2 / (2 * sigma**2)) * sp.cos(nu * z) * sp.exp(sp.I * omega_r * z),
        (z, -sp.oo, sp.oo),
    )
    ft_expected = sp.sqrt(2 * sp.pi) * A * sigma * sp.exp(-sigma**2 * (omega_r**2 + nu**2) / 2) * sp.cosh(sigma**2 * nu * omega_r)
    ft_diff = sp.simplify(ft_shifted.rewrite(sp.exp) - ft_expected.rewrite(sp.exp))
    assert ft_diff == 0, f"Fourier mismatch: {ft_diff}"
    # Also verify exact evenness in omega_r for real omega_r
    assert sp.simplify(ft_expected.subs(omega_r, -omega_r) - ft_expected) == 0

    # Verify alpha = sigma * nu -> tilde_Psi(0) = exp(-alpha^2 / 2)
    tilde_psi = sp.exp(-sigma**2 * (omega_r**2 + nu**2) / 2) * sp.cosh(sigma * alpha * omega_r)
    tilde_0 = sp.simplify(tilde_psi.subs({omega_r: 0, nu: alpha / sigma}))
    assert sp.simplify(tilde_0 - sp.exp(-alpha**2 / 2)) == 0

    # 2. Exact moment polynomials B_v^l and B_psi^l (Eqs. 8 & 10 of 2606.02146)
    # Compute <u^k> = int e^{-u^2/2} cos(alpha u) u^k du / (sqrt(2 pi) e^{-alpha^2/2})
    u_r = sp.Symbol("u_r", real=True)
    def gauss_cos_moment(k):
        num = sp.integrate(u_r**k * sp.exp(-u_r**2 / 2) * sp.cos(alpha * u_r), (u_r, -sp.oo, sp.oo))
        den = sp.sqrt(2 * sp.pi) * sp.exp(-alpha**2 / 2)
        return sp.simplify(num / den)

    m0 = gauss_cos_moment(0)
    m2 = gauss_cos_moment(2)
    m4 = gauss_cos_moment(4)
    assert m0 == 1
    assert sp.simplify(m2 - (1 - alpha**2)) == 0
    assert sp.simplify(m4 - (alpha**4 - 6 * alpha**2 + 3)) == 0
    # Verify odd moments vanish
    assert gauss_cos_moment(1) == 0
    assert gauss_cos_moment(3) == 0

    # 3. Verify exact l=2 leading asymptotic coefficients a_7, a_8 (Eq. 11) and ratio (Eq. 12)
    # Eq. (5): Psi_tail^l ~ 4*(-1)^l / [(2l+1)!!]^2 * r^{l+1} * [ (2l+3)! I_l(Psi0) t^{-(2l+4)} - (2l+2)! I_l(v0) t^{-(2l+3)} ]
    ell_v = 2
    dbl_fac = sp.Integer(15) # (2*2+1)!! = 5!! = 15
    pref_5 = sp.Rational(4 * ((-1) ** ell_v), dbl_fac**2) # 4/225
    # b_0^2 = 1, b_1^2 = 3 (for w_2(r) = r^3)
    c7_mag = sp.simplify(pref_5 * sp.factorial(2 * ell_v + 2) * 3) # (4/225)*720*3 = 192/5 !
    c8_mag = sp.simplify(pref_5 * sp.factorial(2 * ell_v + 3) * 1) # (4/225)*5040*1 = 448/5 !
    assert c7_mag == sp.Rational(192, 5), c7_mag
    assert c8_mag == sp.Rational(448, 5), c8_mag
    ratio_8_7 = sp.simplify(c8_mag / c7_mag)
    assert ratio_8_7 == sp.Rational(7, 3)

    # Matches printed arXiv:2606.02146 Eq. (11) (p. 3) exactly: 192/5 and 448/5!
    # Ratio a_8 / a_7 = 7/3 * r0 / t (Eq. 12).

    # 4. Exact critical frequency nu_c from Eq. (4) of arXiv:2606.02146
    wR, wI, nu_s = sp.symbols("wR wI nu_s", positive=True)
    # Exponent of Q_n = 1/2 * [ alpha^2 - (sigma*wR - alpha)^2 + (sigma*wI)^2 ]
    exp_arg = sp.expand(alpha**2 - (sigma * wR - alpha) ** 2 + (sigma * wI) ** 2).subs(alpha, sigma * nu_s)
    # Coefficient of sigma^2 is 2*wR*nu_s - wR^2 + wI^2
    nu_c_expr = sp.solve(exp_arg / sigma**2, nu_s)[0]
    assert sp.simplify(nu_c_expr - (wR**2 - wI**2) / (2 * wR)) == 0

    # 80-dps Arb evaluation for Schwarzschild l=2,n=0 QNM (Berti et al. standard)
    wR_a = flint.arb("0.37367168441804183")
    wI_a = flint.arb("0.08896231568893570")
    nu_c_a = (wR_a**2 - wI_a**2) / (2 * wR_a)

    # Exact suppression factors e^{alpha^2/2} for alpha in [0..5]
    supp_table = {}
    for a_i in [0, 1, 2, 3, 4, 5]:
        aa = flint.arb(a_i)
        efac = (aa**2 / 2).exp()
        supp_table[str(a_i)] = {
            "exp_neg_alpha2_half": float((-aa**2 / 2).exp().mid()),
            "suppression_factor": float(efac.mid()),
            "suppression_factor_80dps": str(efac.mid())[:28],
        }

    # Verify exact ratio a8/a7 at r0=100 for t in [300, 400, 1300]
    sublead_ratios = {}
    for t_i in [300, 400, 1300]:
        sublead_ratios[str(t_i)] = float((flint.arb(7) / 3 * flint.arb(100) / flint.arb(t_i)).mid())

    # 5. Exact Kerr horizon quantities & prograde ISCO spin suppression (arXiv:2612.29348 Eq. 5)
    a_k, M_k, m_k = sp.symbols("a_k M_k m_k", positive=True)
    r_plus = M_k + sp.sqrt(M_k**2 - a_k**2)
    r_minus = M_k - sp.sqrt(M_k**2 - a_k**2)
    Omega_H = a_k / (2 * M_k * r_plus)
    kappa_H = (r_plus - r_minus) / (4 * M_k * r_plus)
    y_kerr = sp.simplify(m_k * Omega_H / kappa_H)
    assert sp.simplify(y_kerr - m_k * a_k / sp.sqrt(M_k**2 - a_k**2)) == 0

    kerr_table = []
    K0_a = flint.arb(YIN_TABLE_I[0][1])
    for a_str, c_str in YIN_TABLE_I:
        aa = flint.arb(a_str)
        cc = flint.arb(c_str)
        yy = flint.arb(2) * aa / (flint.arb(1) - aa**2).sqrt()
        exp_pi_y = (flint.arb.pi() * yy).exp()
        KK = cc * exp_pi_y
        kerr_table.append({
            "a_over_M": float(aa.mid()),
            "y_a": float(yy.mid()),
            "c22_ISCO_printed": float(cc.mid()),
            "exp_neg_pi_y": float((-flint.arb.pi() * yy).exp().mid()),
            "K_a": float(KK.mid()),
            "K_over_K0": float((KK / K0_a).mid()),
        })

    # Also verify exact numerical quadrature check of Fourier identity at sigma=6, nu=0.5, omega=0.2
    sig_m, nu_m, om_m = mp.mpf(6), mp.mpf("0.5"), mp.mpf("0.2")
    q_ft = mp.quad(lambda zz: mp.exp(-zz**2 / (2 * sig_m**2)) * mp.cos(nu_m * zz) * mp.cos(om_m * zz), [-mp.inf, mp.inf])
    ex_ft = mp.sqrt(2 * mp.pi) * sig_m * mp.exp(-sig_m**2 * (om_m**2 + nu_m**2) / 2) * mp.cosh(sig_m**2 * nu_m * om_m)
    ft_quad_err = abs(q_ft - ex_ft)
    assert ft_quad_err < mp.mpf("1e-75")

    return {
        "theorem": "T2_spectral_and_kerr_spin_suppression",
        "sympy_version": sp.__version__,
        "flint_version": flint.__version__,
        "mpmath_version": mp.__version__,
        "dps": 80,
        "identities_zero": {
            "fourier_transform_diff": str(ft_diff),
            "tilde_psi_0_minus_exp": str(sp.simplify(tilde_0 - sp.exp(-alpha**2 / 2))),
            "moment_m2_diff": str(sp.simplify(m2 - (1 - alpha**2))),
            "moment_m4_diff": str(sp.simplify(m4 - (alpha**4 - 6 * alpha**2 + 3))),
            "nu_c_diff": str(sp.simplify(nu_c_expr - (wR**2 - wI**2) / (2 * wR))),
            "kerr_y_diff": str(sp.simplify(y_kerr - m_k * a_k / sp.sqrt(M_k**2 - a_k**2))),
        },
        "ft_80dps_quad_err": mp.nstr(ft_quad_err, 6),
        "leaver_moments": {"m0": str(m0), "m2": str(m2), "m4": str(m4)},
        "l2_coeff_prefactors": {"c7_exact_no_sqrt3": str(c7_mag), "c8_exact_no_sqrt3": str(c8_mag), "ratio_c8_over_c7": str(ratio_8_7)},
        "nu_c_schwarzschild_l2n0": float(nu_c_a.mid()),
        "nu_c_80dps": str(nu_c_a.mid())[:28],
        "gaussian_suppression_table": supp_table,
        "subleading_ratio_r0_100": sublead_ratios,
        "kerr_y_formula": str(y_kerr),
        "kerr_isco_table": kerr_table,
        "kerr_K_max_entry": max(kerr_table, key=lambda d: d["K_a"]),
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
        print(f"T2_BUILD_OK -> {OUT_PATH}")
    if args.verify:
        ref = json.loads(OUT_PATH.read_text())
        assert json.dumps(data, sort_keys=True) == json.dumps(ref, sort_keys=True), "T2 mismatch vs saved JSON!"
        print("T2_VERIFY_OK nu_c=" + f"{data['nu_c_schwarzschild_l2n0']:.6f}" + " ft_err=" + data["ft_80dps_quad_err"])


if __name__ == "__main__":
    main()
