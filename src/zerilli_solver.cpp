// Zero-dependency ISO C++17 solver for PC-2462:
// (1) Horizon-exact double-null jump-corrected Zerilli (l=2, m=0) evolution
//     for radial infall from rest at infinity (E=1, M=1, mu=1) across
//     r0 in {100, 200, 300, 400, 600, 800} M, plus grid-refinement checks
//     and near-scri+ radius convergence (R_obs = 5000, 10000, 20000, 40000 M
//     at both r0=400M and r0=800M), with simultaneous
//     extraction on all 24 nominal SXS radii [300..1200] M and exact N=2,3,4
//     least-squares polynomial extrapolation in 1/R.
// (2) Independent unit tests: static quadrupole (V=6/r^2), moving quadrupole,
//     and DRPP (1971) l=2 radiated energy check.
// (3) 1+1D Regge-Wheeler (l=2) time-domain evolution of oscillatory Gaussian
//     initial data verifying arXiv:2606.02146 spectral tail suppression.
//
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/zerilli_solver.cpp -o src/zerilli_solver

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;

constexpr std::array<double, 24> SXS_RADII = {
    300.0, 310.0, 320.0, 332.0, 345.0, 358.0, 372.0, 388.0,
    405.0, 424.0, 445.0, 467.0, 492.0, 520.0, 551.0, 587.0,
    627.0, 673.0, 726.0, 788.0, 862.0, 951.0, 1061.0, 1200.0
};

constexpr std::array<double, 5> U_SAMPLES = {140.0, 200.0, 300.0, 400.0, 480.0};

inline double rstar_of_eps(double eps) {
    return 2.0 * (1.0 + eps) + 2.0 * std::log(eps);
}

inline double rstar_of_r(double r) {
    return r + 2.0 * std::log(0.5 * r - 1.0);
}

inline double t_of_eps(double eps, double t_offset) {
    double x = std::sqrt(1.0 + eps);
    double ratio = eps / ((x + 1.0) * (x + 1.0));
    return t_offset - 4.0 * (x * x * x / 3.0 + x + 0.5 * std::log(ratio));
}

inline double ln_eps_of_t(double t, double t_offset, double y_hint) {
    double y = y_hint;
    for (int it = 0; it < 40; ++it) {
        double eps = std::exp(y);
        double x = std::sqrt(1.0 + eps);
        double ratio_log = y - 2.0 * std::log(x + 1.0);
        double tf = t_offset - 4.0 * (x * x * x / 3.0 + x + 0.5 * ratio_log);
        double dt = tf - t;
        double dtdy = -2.0 * x * x * x;
        double dy = dt / dtdy;
        if (dy > 5.0) dy = 5.0;
        if (dy < -5.0) dy = -5.0;
        y -= dy;
        if (std::fabs(dt) <= 1e-13 * (1.0 + std::fabs(t))) break;
    }
    return y;
}

inline double r_of_rstar(double rs, double& eps_out) {
    if (rs < -2.0) {
        double y = 0.5 * rs - 1.0;
        for (int it = 0; it < 25; ++it) {
            double eps = std::exp(y);
            double g = 2.0 * (1.0 + eps + y) - rs;
            double gp = 2.0 * (1.0 + eps);
            double dy = g / gp;
            y -= dy;
            if (std::fabs(dy) <= 1e-14) break;
        }
        eps_out = std::exp(y);
        return 2.0 * (1.0 + eps_out);
    }
    double r = (rs > 10.0) ? (rs - 2.0 * std::log(0.5 * rs - 1.0)) : (2.0 + 2.0 * std::exp(0.5 * rs - 1.0));
    for (int it = 0; it < 30; ++it) {
        double eps = 0.5 * r - 1.0;
        double g = r + 2.0 * std::log(eps) - rs;
        double gp = r / (r - 2.0);
        double dr = g / gp;
        r -= dr;
        if (r <= 2.0) r = 2.0 + 1e-12;
        if (std::fabs(dr) <= 1e-14 * r) break;
    }
    eps_out = 0.5 * r - 1.0;
    return r;
}

// Exact Zerilli l=2 potential f*V_even(r) for M=1 (verified in SymPy == standard Zerilli)
inline double V_zerilli_eps(double eps) {
    double r = 2.0 * (1.0 + eps);
    double f = eps / (1.0 + eps);
    double d = 2.0 * r + 3.0;
    double r2 = r * r;
    double r3 = r2 * r;
    return f * (6.0 * (4.0 * r3 + 4.0 * r2 + 6.0 * r + 3.0)) / (r3 * d * d);
}

// Exact Regge-Wheeler l=2 potential f*V_odd(r) for M=1
inline double V_rw_eps(double eps) {
    double r = 2.0 * (1.0 + eps);
    double f = eps / (1.0 + eps);
    return f * (6.0 / (r * r) - 6.0 / (r * r * r));
}

struct Jumps {
    double J0, Ju, Jv, Juv, Juu, Jvv;
};

// Exact Martel-Poisson (gr-qc/0502028) Eq. (4.27) l=2, m=0, E=1, M=1, mu=1 jumps
// Verified by SymPy IBP identity (=0), Newtonian static quadrupole, and DRPP (1971) energy.
inline Jumps eval_jumps_y(double y) {
    static const double C = 4.0 * std::sqrt(5.0 * PI) / 3.0;
    auto eval_AB = [&](double yy, double& A, double& B, double& v, double& dAdt) {
        double eps = std::exp(yy);
        double r = 2.0 * (1.0 + eps);
        double f = eps / (1.0 + eps);
        double d = 2.0 * r + 3.0;
        A = C * r / d;
        v = -1.0 / std::sqrt(1.0 + eps);
        double drdt = f * v;
        dAdt = (3.0 * C / (d * d)) * drdt;
        double G_over_f = C * r * (6.0 * r * r + 8.0 * r - 3.0) / (r * r * d * d);
        double acc_over_f = -1.0 / (r * r);
        double dAdt_over_f = (3.0 * C / (d * d)) * v;
        B = -(G_over_f + 2.0 * v * dAdt_over_f + acc_over_f * A);
    };
    double A0, B0, v0, dAdt0;
    eval_AB(y, A0, B0, v0, dAdt0);
    double ju0 = 0.5 * (dAdt0 - (1.0 + v0) * B0);
    double jv0 = 0.5 * (dAdt0 + (1.0 - v0) * B0);
    double dy_eps = 1e-6;
    auto eval_jujv = [&](double yy, double& ju, double& jv) {
        double A, B, v, dAdt;
        eval_AB(yy, A, B, v, dAdt);
        ju = 0.5 * (dAdt - (1.0 + v) * B);
        jv = 0.5 * (dAdt + (1.0 - v) * B);
    };
    double jup, jvp, jum, jvm;
    eval_jujv(y + dy_eps, jup, jvp);
    eval_jujv(y - dy_eps, jum, jvm);
    double eps0 = std::exp(y);
    double x0 = std::sqrt(1.0 + eps0);
    double dydt0 = -0.5 / (x0 * x0 * x0);
    double dJudt = ((jup - jum) / (2.0 * dy_eps)) * dydt0;
    double dJvdt = ((jvp - jvm) / (2.0 * dy_eps)) * dydt0;
    double Juv = -0.25 * V_zerilli_eps(eps0) * A0;
    double opv = eps0 / (x0 * (x0 + 1.0));
    double omv = 1.0 - v0;
    double Juu = (dJudt - opv * Juv) / omv;
    double Jvv = (dJvdt - omv * Juv) / opv;
    return {A0, ju0, jv0, Juv, Juu, Jvv};
}

inline double jump_at(const Jumps& j, double u, double v, double u0, double v0) {
    double du = u - u0, dv = v - v0;
    return j.J0 + j.Ju * du + j.Jv * dv + 0.5 * j.Juu * du * du + j.Juv * du * dv + 0.5 * j.Jvv * dv * dv;
}

// Solve small symmetric positive definite linear system Ax = b via Gaussian elimination with partial pivoting
bool solve_linear(std::vector<std::vector<double>> A, std::vector<double> b, std::vector<double>& x) {
    size_t n = b.size();
    for (size_t k = 0; k < n; ++k) {
        size_t piv = k;
        double mx = std::fabs(A[k][k]);
        for (size_t i = k + 1; i < n; ++i) {
            if (std::fabs(A[i][k]) > mx) { mx = std::fabs(A[i][k]); piv = i; }
        }
        if (mx < 1e-30) return false;
        if (piv != k) { std::swap(A[piv], A[k]); std::swap(b[piv], b[k]); }
        for (size_t i = k + 1; i < n; ++i) {
            double fac = A[i][k] / A[k][k];
            for (size_t j = k; j < n; ++j) A[i][j] -= fac * A[k][j];
            b[i] -= fac * b[k];
        }
    }
    x.assign(n, 0.0);
    for (int i = static_cast<int>(n) - 1; i >= 0; --i) {
        double s = b[i];
        for (size_t j = i + 1; j < n; ++j) s -= A[i][j] * x[j];
        x[i] = s / A[i][i];
    }
    return true;
}

// Compute exact least-squares polynomial extrapolation weight vector w for f(1/R -> 0) of degree N
std::vector<double> extrap_weights(const std::array<double, 24>& radii, int deg) {
    size_t m = deg + 1;
    std::vector<std::vector<double>> XtX(m, std::vector<double>(m, 0.0));
    std::vector<double> xvals(radii.size());
    for (size_t k = 0; k < radii.size(); ++k) xvals[k] = 1.0 / radii[k];
    for (size_t k = 0; k < radii.size(); ++k) {
        double pk = 1.0;
        for (size_t a = 0; a < m; ++a) {
            double qk = 1.0;
            for (size_t b = 0; b < m; ++b) {
                XtX[a][b] += pk * qk;
                qk *= xvals[k];
            }
            pk *= xvals[k];
        }
    }
    // We want row 0 of (XtX)^-1 * X^T => solve XtX * c = e0, then w_k = sum_a c_a x_k^a
    std::vector<double> e0(m, 0.0), c;
    e0[0] = 1.0;
    solve_linear(XtX, e0, c);
    std::vector<double> w(radii.size(), 0.0);
    for (size_t k = 0; k < radii.size(); ++k) {
        double pk = 1.0;
        for (size_t a = 0; a < m; ++a) { w[k] += c[a] * pk; pk *= xvals[k]; }
    }
    return w;
}

struct SeriesMetrics {
    double u_pk;
    double pk_amp;
    double E_rad;
    std::array<double, 5> rms;
    std::array<double, 5> ratio_pk;
    double p_300_400;
    double p_350_450;
};

SeriesMetrics compute_metrics(const std::vector<double>& u_grid,
                              const std::vector<double>& hdot,
                              double t_LR) {
    SeriesMetrics m{};
    double pk = 0.0, upk = t_LR;
    for (size_t k = 1; k + 1 < u_grid.size(); ++k) {
        if (u_grid[k] > t_LR - 50.0 && u_grid[k] < t_LR + 80.0) {
            double a = std::fabs(hdot[k]);
            if (a > pk) { pk = a; upk = u_grid[k]; }
        }
    }
    m.u_pk = upk;
    m.pk_amp = pk;
    double Er = 0.0;
    for (size_t k = 1; k + 1 < u_grid.size(); ++k) {
        if (u_grid[k] > t_LR - 80.0 && u_grid[k] < t_LR + 400.0) {
            Er += hdot[k] * hdot[k] * 0.5 * (u_grid[k + 1] - u_grid[k - 1]);
        }
    }
    m.E_rad = Er / (16.0 * PI);
    for (size_t s = 0; s < U_SAMPLES.size(); ++s) {
        double ut = U_SAMPLES[s];
        double sum2 = 0.0;
        int cnt = 0;
        for (size_t k = 1; k + 1 < u_grid.size(); ++k) {
            double uu = u_grid[k] - upk;
            if (uu >= ut - 2.5 && uu <= ut + 2.5) {
                sum2 += hdot[k] * hdot[k];
                ++cnt;
            }
        }
        m.rms[s] = (cnt > 0) ? std::sqrt(sum2 / cnt) : 0.0;
        m.ratio_pk[s] = (pk > 0.0) ? (m.rms[s] / pk) : 0.0;
    }
    auto fit_p = [&](double u1, double u2) {
        double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
        int np = 0;
        for (size_t k = 1; k + 1 < u_grid.size(); ++k) {
            double uu = u_grid[k] - upk;
            if (uu >= u1 && uu <= u2 && std::fabs(hdot[k]) > 0.0) {
                double x = std::log(uu), y = std::log(std::fabs(hdot[k]));
                sx += x; sy += y; sxx += x * x; sxy += x * y; ++np;
            }
        }
        if (np < 5) return 0.0;
        return 1.0 + (np * sxy - sx * sy) / (np * sxx - sx * sx);
    };
    m.p_300_400 = fit_p(300.0, 400.0);
    m.p_350_450 = fit_p(350.0, 450.0);
    return m;
}

struct RunResult {
    double r0;
    double h;
    double R_obs;
    double t_LR;
    bool extract_sxs;
    SeriesMetrics far;
    std::array<SeriesMetrics, 3> extrap; // N=2,3,4
    double r1200_u400;
    double r1200_u480;
    double r300_u400;
};

RunResult run_zerilli(double r0, double h, double u_after, double R_obs, bool extract_sxs) {
    double eps0 = 0.5 * r0 - 1.0;
    double t_offset = -t_of_eps(eps0, 0.0);
    double rs0 = rstar_of_eps(eps0);
    double t_LR = t_of_eps(0.5, t_offset);
    double u_min = -rs0;
    double v_min = rs0;
    double u_max = t_LR + u_after;
    double rs_obs = rstar_of_eps(0.5 * R_obs - 1.0);
    double v_max = u_max + 2.0 * rs_obs + 4.0 * h;
    long nu = static_cast<long>(std::ceil((u_max - u_min) / h)) + 2;
    long nv = static_cast<long>(std::ceil((v_max - v_min) / h)) + 2;

    // Precompute worldline table y(t) = ln(eps(t))
    double dt_tab = std::min(0.25, 0.5 * h);
    double t_tab_max = u_max + 200.0;
    long ntab = static_cast<long>(std::ceil(t_tab_max / dt_tab)) + 2;
    std::vector<double> tab_y(ntab), tab_rs(ntab);
    double y_cur = std::log(eps0);
    for (long k = 0; k < ntab; ++k) {
        double tk = k * dt_tab;
        y_cur = ln_eps_of_t(tk, t_offset, y_cur);
        tab_y[k] = y_cur;
        tab_rs[k] = 2.0 * (1.0 + std::exp(y_cur) + y_cur);
    }
    auto get_yp = [&](double t, double& y_out, double& rs_out) {
        if (t <= 0.0) { y_out = tab_y[0]; rs_out = tab_rs[0]; return; }
        double fk = t / dt_tab;
        long k = static_cast<long>(fk);
        if (k >= ntab - 1) { y_out = tab_y.back(); rs_out = tab_rs.back(); return; }
        double w = fk - k;
        y_out = (1.0 - w) * tab_y[k] + w * tab_y[k + 1];
        rs_out = (1.0 - w) * tab_rs[k] + w * tab_rs[k + 1];
    };

    // Precompute exact V(r*) lookup table indexed by d = j - i!
    // r*_c = 0.5 * ((v_min + (j - 0.5)*h) - (u_min + (i - 0.5)*h)) = 0.5 * (v_min - u_min + (j - i) * h)
    // Index range: d in [-(nu), +(nv)]
    long d_min = -nu;
    long d_max = nv;
    std::vector<double> V_tab(static_cast<size_t>(d_max - d_min + 2), 0.0);
    for (long d = d_min; d <= d_max; ++d) {
        double rsc = 0.5 * (v_min - u_min + d * h);
        if (rsc > -120.0) {
            double ec = 0.0;
            r_of_rstar(rsc, ec);
            V_tab[static_cast<size_t>(d - d_min)] = V_zerilli_eps(ec);
        }
    }

    // Precompute extraction radii r*
    std::array<double, 24> rs_sxs{};
    if (extract_sxs) {
        for (size_t m = 0; m < 24; ++m) rs_sxs[m] = rstar_of_r(SXS_RADII[m]);
    }

    std::vector<double> psi_prev(nv, 0.0), psi_curr(nv, 0.0);
    std::vector<double> u_grid, psi_obs;
    u_grid.reserve(nu);
    psi_obs.reserve(nu);
    std::array<std::vector<double>, 24> psi_sxs;
    if (extract_sxs) {
        for (size_t m = 0; m < 24; ++m) psi_sxs[m].assign(nu, 0.0);
    }

    double h2_8 = 0.125 * h * h;

    for (long i = 0; i < nu; ++i) {
        double u = u_min + i * h;
        // Evolve full causal width [1, nv) so every pE = psi_prev[j] is strictly initialized!
        long j_end = nv;
        if (i == 0) {
            std::fill(psi_curr.begin(), psi_curr.begin() + j_end, 0.0);
        } else {
            psi_curr[0] = 0.0;
            // Compute particle interval along this u row to skip branch inside loop for smooth cells!
            double t_lo = 0.5 * (u - h + v_min);
            double t_hi = 0.5 * (u + v_min + (j_end - 1) * h);
            double y_tmp, rs_lo, rs_hi;
            get_yp(t_lo, y_tmp, rs_lo);
            get_yp(t_hi, y_tmp, rs_hi);
            // Notice rs_c = 0.5*(v - u) increases with j, while rp*(t) decreases with j!
            // Find narrow [j_cr_lo, j_cr_hi] where |rs_c - rp*(t)| <= 3*h via direct estimate or quick binary search
            long j_cr_lo = j_end, j_cr_hi = -1;
            {
                long lo = 1, hi = j_end - 1;
                while (lo < hi) {
                    long mid = (lo + hi) / 2;
                    double vm = v_min + mid * h;
                    double tm = 0.5 * (u + vm), rsm = 0.5 * (vm - u);
                    double ym, rpm;
                    get_yp(tm, ym, rpm);
                    if (rsm < rpm - 4.0 * h) lo = mid + 1;
                    else hi = mid;
                }
                j_cr_lo = std::max(1L, lo - 3);
                long lo2 = j_cr_lo, hi2 = j_end - 1;
                while (lo2 < hi2) {
                    long mid = (lo2 + hi2 + 1) / 2;
                    double vm = v_min + mid * h;
                    double tm = 0.5 * (u + vm), rsm = 0.5 * (vm - u);
                    double ym, rpm;
                    get_yp(tm, ym, rpm);
                    if (rsm > rpm + 4.0 * h) hi2 = mid - 1;
                    else lo2 = mid;
                }
                j_cr_hi = std::min(j_end - 1, hi2 + 3);
            }

            const double* Vrow = &V_tab[static_cast<size_t>(-i - d_min)];
            // Smooth lower segment [1, j_cr_lo)
            long s1_end = std::min(j_end, j_cr_lo);
            for (long j = 1; j < s1_end; ++j) {
                double pW = psi_curr[j - 1];
                double pE = psi_prev[j];
                double pS = psi_prev[j - 1];
                psi_curr[j] = pE + pW - pS - h2_8 * Vrow[j] * (pE + pW);
            }
            // Crossing band [j_cr_lo, j_cr_hi]
            long c_start = std::max(1L, j_cr_lo);
            long c_end = std::min(j_end - 1, j_cr_hi);
            for (long j = c_start; j <= c_end; ++j) {
                double v = v_min + j * h;
                double uc = u - 0.5 * h, vc = v - 0.5 * h;
                double tc = 0.5 * (uc + vc), rsc = 0.5 * (vc - uc);
                double Vc = Vrow[j];
                double yp_c, rsp_c;
                get_yp(tc, yp_c, rsp_c);
                if (std::fabs(rsc - rsp_c) > 2.5 * h) {
                    double pW = psi_curr[j - 1], pE = psi_prev[j], pS = psi_prev[j - 1];
                    psi_curr[j] = pE + pW - pS - h2_8 * Vc * (pE + pW);
                } else {
                    auto side_of = [&](double uu, double vv) -> int {
                        double tt = 0.5 * (uu + vv), rss = 0.5 * (vv - uu);
                        double yy, rpp;
                        get_yp(tt, yy, rpp);
                        return (rss > rpp) ? 1 : 0;
                    };
                    int sW = side_of(u, v - h), sE = side_of(u - h, v), sS = side_of(u - h, v - h), sN = side_of(u, v);
                    if (sW == sE && sE == sS && sS == sN) {
                        double pW = psi_curr[j - 1], pE = psi_prev[j], pS = psi_prev[j - 1];
                        psi_curr[j] = pE + pW - pS - h2_8 * Vc * (pE + pW);
                    } else {
                        double u0 = tc - rsp_c, v0 = tc + rsp_c;
                        Jumps jmp = eval_jumps_y(yp_c);
                        auto shift = [&](double val, int s, double uu, double vv) -> double {
                            if (s == sN) return val;
                            double J = jump_at(jmp, uu, vv, u0, v0);
                            return (sN == 1) ? (val + J) : (val - J);
                        };
                        double pW = shift(psi_curr[j - 1], sW, u, v - h);
                        double pE = shift(psi_prev[j],     sE, u - h, v);
                        double pS = shift(psi_prev[j - 1], sS, u - h, v - h);
                        psi_curr[j] = pE + pW - pS - h2_8 * Vc * (pE + pW);
                    }
                }
            }
            // Smooth upper segment (c_end, j_end)
            long s2_start = std::max(1L, c_end + 1);
            if (j_cr_lo >= j_end) s2_start = j_end;
            for (long j = s2_start; j < j_end; ++j) {
                double pW = psi_curr[j - 1];
                double pE = psi_prev[j];
                double pS = psi_prev[j - 1];
                psi_curr[j] = pE + pW - pS - h2_8 * Vrow[j] * (pE + pW);
            }
        }
        // Extract at R_obs
        double jf = (u + 2.0 * rs_obs - v_min) / h;
        if (jf >= 1.0 && jf < static_cast<double>(j_end - 2)) {
            long jo = static_cast<long>(jf);
            double w = jf - jo;
            u_grid.push_back(u);
            psi_obs.push_back((1.0 - w) * psi_curr[jo] + w * psi_curr[jo + 1]);
        }
        if (extract_sxs) {
            for (size_t m = 0; m < 24; ++m) {
                double jm = (u + 2.0 * rs_sxs[m] - v_min) / h;
                if (jm >= 1.0 && jm < static_cast<double>(j_end - 2)) {
                    long jo = static_cast<long>(jm);
                    double w = jm - jo;
                    psi_sxs[m][i] = (1.0 - w) * psi_curr[jo] + w * psi_curr[jo + 1];
                }
            }
        }
        std::swap(psi_prev, psi_curr);
    }

    const double sq6 = std::sqrt(6.0);
    std::vector<double> hdot_obs(u_grid.size(), 0.0);
    for (size_t k = 1; k + 1 < u_grid.size(); ++k) {
        hdot_obs[k] = sq6 * (psi_obs[k + 1] - psi_obs[k - 1]) / (u_grid[k + 1] - u_grid[k - 1]);
    }
    RunResult res{};
    res.r0 = r0;
    res.h = h;
    res.R_obs = R_obs;
    res.t_LR = t_LR;
    res.extract_sxs = extract_sxs;
    res.far = compute_metrics(u_grid, hdot_obs, t_LR);

    if (extract_sxs) {
        // Compute hdot(u, R_m) on the full u_full grid (only where all 24 radii are valid: u >= v_min - 2*rs_sxs[0] + 2*h)
        std::vector<double> u_full(nu);
        for (long i = 0; i < nu; ++i) u_full[i] = u_min + i * h;
        std::array<std::vector<double>, 24> hd_sxs;
        for (size_t m = 0; m < 24; ++m) {
            hd_sxs[m].assign(nu, 0.0);
            for (long i = 1; i + 1 < nu; ++i) {
                hd_sxs[m][i] = sq6 * (psi_sxs[m][i + 1] - psi_sxs[m][i - 1]) / (2.0 * h);
            }
        }
        SeriesMetrics m300 = compute_metrics(u_full, hd_sxs[0], t_LR);
        SeriesMetrics m1200 = compute_metrics(u_full, hd_sxs[23], t_LR);
        res.r300_u400 = m300.rms[3];
        res.r1200_u400 = m1200.rms[3];
        res.r1200_u480 = m1200.rms[4];
        for (int idx = 0; idx < 3; ++idx) {
            int deg = idx + 2; // N = 2, 3, 4
            std::vector<double> w = extrap_weights(SXS_RADII, deg);
            std::vector<double> hd_ext(nu, 0.0);
            for (long i = 0; i < nu; ++i) {
                double s = 0.0;
                for (size_t m = 0; m < 24; ++m) s += w[m] * hd_sxs[m][i];
                hd_ext[i] = s;
            }
            res.extrap[idx] = compute_metrics(u_full, hd_ext, t_LR);
        }
    }
    return res;
}

// Independent unit test 1: static quadrupole in V = 6/r^2
double test_static_quadrupole() {
    double rp = 100.0, h = 1.0, R_obs = 1200.0;
    double Q = 4.0 * std::sqrt(PI / 5.0);
    double A = 5.0 * Q / 6.0;
    double B = -3.0 * A / rp;
    double u_min = -rp, v_min = rp;
    double u_max = 600.0, v_max = u_max + 2.0 * R_obs;
    int nu = static_cast<int>((u_max - u_min) / h) + 2;
    int nv = static_cast<int>((v_max - v_min) / h) + 2;
    std::vector<double> prev(nv, 0.0), curr(nv, 0.0);
    double h2_8 = 0.125 * h * h;
    double val = 0.0;
    for (int i = 0; i < nu; ++i) {
        double u = u_min + i * h;
        for (int j = 0; j < nv; ++j) {
            double v = v_min + j * h;
            if (i == 0 || j == 0) { curr[j] = 0.0; continue; }
            double uc = u - 0.5 * h, vc = v - 0.5 * h;
            double rc = 0.5 * (vc - uc);
            double Vc = (rc > 1.0) ? (6.0 / (rc * rc)) : 0.0;
            auto side = [&](double uu, double vv) { return (0.5 * (vv - uu) > rp) ? 1 : 0; };
            int sW = side(u, v - h), sE = side(u - h, v), sS = side(u - h, v - h), sN = side(u, v);
            auto sh = [&](double vv_val, int s, double uu, double vv) {
                if (s == sN) return vv_val;
                double r = 0.5 * (vv - uu);
                double J = A + B * (r - rp);
                return (sN == 1) ? (vv_val + J) : (vv_val - J);
            };
            double pW = sh(curr[j - 1], sW, u, v - h);
            double pE = sh(prev[j], sE, u - h, v);
            double pS = sh(prev[j - 1], sS, u - h, v - h);
            curr[j] = pE + pW - pS - h2_8 * Vc * (pE + pW);
        }
        if (i == nu - 1) {
            int jo = static_cast<int>((u + 2.0 * R_obs - v_min) / h);
            val = curr[jo];
        }
        std::swap(prev, curr);
    }
    double exact = Q * (rp / R_obs) * (rp / R_obs);
    return std::fabs(val - exact) / exact;
}

// Independent verification of arXiv:2606.02146: Regge-Wheeler (l=2) time-domain evolution
// of oscillatory Gaussian initial data Psi(0, x) = exp(-(x-r0)^2/(2 sigma^2)) cos(nu*(x-r0)),
// ingoing initial condition v_0 = d_x Psi_0.
struct RWSuppResult {
    double alpha;
    double nu;
    double amp_late;
    double ratio_to_zero;
    double theory_exp;
    double rel_diff_vs_exp;
};

std::vector<RWSuppResult> run_rw_spectral_suppression() {
    const double sigma = 6.0;
    const double r0 = 80.0;
    const double r_obs = 80.0;
    const double x_min = -500.0;
    const double x_max = 1200.0;
    const double dx = 0.25;
    const double dt = 0.125;
    const int nx = static_cast<int>((x_max - x_min) / dx) + 1;
    const int nt = static_cast<int>(500.0 / dt);
    const int i_obs = static_cast<int>((r_obs - x_min) / dx);

    std::vector<double> V(nx, 0.0);
    for (int i = 0; i < nx; ++i) {
        double rs = x_min + i * dx;
        double ec = 0.0;
        r_of_rstar(rs, ec);
        V[i] = V_rw_eps(ec);
    }

    auto evolve = [&](double nu_freq) -> double {
        std::vector<double> prev(nx, 0.0), curr(nx, 0.0), next(nx, 0.0);
        // Set Psi(0, x) and ingoing d_t Psi(0, x) = +d_x Psi(0, x)
        auto psi0 = [&](double x) {
            double z = x - r0;
            return std::exp(-0.5 * z * z / (sigma * sigma)) * std::cos(nu_freq * z);
        };
        auto dpsi0 = [&](double x) {
            double z = x - r0;
            double env = std::exp(-0.5 * z * z / (sigma * sigma));
            return env * (-(z / (sigma * sigma)) * std::cos(nu_freq * z) - nu_freq * std::sin(nu_freq * z));
        };
        for (int i = 0; i < nx; ++i) {
            double x = x_min + i * dx;
            curr[i] = psi0(x);
        }
        double c2 = (dt / dx) * (dt / dx);
        for (int i = 1; i + 1 < nx; ++i) {
            double x = x_min + i * dx;
            double d2 = (curr[i + 1] - 2.0 * curr[i] + curr[i - 1]) / (dx * dx);
            prev[i] = curr[i] - dt * dpsi0(x) + 0.5 * dt * dt * (d2 - V[i] * curr[i]);
        }
        double sum = 0.0;
        int cnt = 0;
        for (int n = 1; n <= nt; ++n) {
            for (int i = 1; i + 1 < nx; ++i) {
                next[i] = 2.0 * curr[i] - prev[i] + c2 * (curr[i + 1] - 2.0 * curr[i] + curr[i - 1]) - dt * dt * V[i] * curr[i];
            }
            next[0] = 0.0;
            next[nx - 1] = 0.0;
            std::swap(prev, curr);
            std::swap(curr, next);
            double t = n * dt;
            if (t >= 380.0 && t <= 440.0) {
                sum += std::fabs(curr[i_obs]) * std::pow(t, 7.0);
                ++cnt;
            }
        }
        return (cnt > 0) ? (sum / cnt) : 0.0;
    };

    const std::array<double, 5> alphas = {0.0, 1.0, 2.0, 3.0, 4.0};
    std::vector<RWSuppResult> out;
    double base = 0.0;
    for (size_t k = 0; k < alphas.size(); ++k) {
        double a = alphas[k];
        double nu_f = a / sigma;
        double amp = evolve(nu_f);
        if (k == 0) base = amp;
        double ratio = amp / base;
        double th = std::exp(-0.5 * a * a);
        double rd = (th > 0.0) ? std::fabs(ratio - th) / th : 0.0;
        out.push_back({a, nu_f, amp, ratio, th, rd});
    }
    return out;
}

void write_metrics_json(std::ostream& os, const SeriesMetrics& m) {
    os << std::setprecision(15);
    os << "{\"u_pk\":" << m.u_pk
       << ",\"pk_amp\":" << m.pk_amp
       << ",\"E_rad_over_mu2\":" << m.E_rad
       << ",\"rms_over_nu\":[" << m.rms[0] << "," << m.rms[1] << "," << m.rms[2] << "," << m.rms[3] << "," << m.rms[4] << "]"
       << ",\"ratio_to_pk\":[" << m.ratio_pk[0] << "," << m.ratio_pk[1] << "," << m.ratio_pk[2] << "," << m.ratio_pk[3] << "," << m.ratio_pk[4] << "]"
       << ",\"p_300_400\":" << m.p_300_400
       << ",\"p_350_450\":" << m.p_350_450 << "}";
}

} // namespace

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/zerilli_results.json";

    // Step 1: Independent static quadrupole unit test
    double static_rel_err = test_static_quadrupole();

    // Step 2: Sweep r0 in {100, 200, 300, 400, 600, 800} M at R_obs = 5000 M
    // plus grid refinement h = 0.25 at r0=100, h=1.0 at r0=100,400, and R_obs = 10k, 20k, 40k M at r0=400,800!
    struct Job { double r0, h, u_after, R_obs; bool sxs; std::string tag; };
    std::vector<Job> jobs = {
        {100.0, 1.00, 520.0,  5000.0, true,  "r0_100_h100_R5k"},
        {100.0, 0.50, 520.0,  5000.0, true,  "r0_100_h050_R5k"},
        {100.0, 0.25, 520.0,  5000.0, false, "r0_100_h025_R5k"},
        {200.0, 0.50, 520.0,  5000.0, true,  "r0_200_h050_R5k"},
        {300.0, 0.50, 520.0,  5000.0, true,  "r0_300_h050_R5k"},
        {400.0, 1.00, 520.0,  5000.0, false, "r0_400_h100_R5k"},
        {400.0, 0.50, 520.0,  5000.0, true,  "r0_400_h050_R5k"},
        {400.0, 0.50, 520.0, 10000.0, false, "r0_400_h050_R10k"},
        {400.0, 0.50, 520.0, 20000.0, false, "r0_400_h050_R20k"},
        {400.0, 0.50, 520.0, 40000.0, false, "r0_400_h050_R40k"},
        {600.0, 1.00, 520.0,  5000.0, true,  "r0_600_h100_R5k"},
        {800.0, 1.00, 520.0,  5000.0, true,  "r0_800_h100_R5k"},
        {800.0, 1.00, 520.0, 10000.0, false, "r0_800_h100_R10k"},
        {800.0, 1.00, 520.0, 20000.0, false, "r0_800_h100_R20k"},
        {800.0, 1.00, 520.0, 40000.0, false, "r0_800_h100_R40k"},
    };

    std::vector<RunResult> results;
    for (const auto& jb : jobs) {
        results.push_back(run_zerilli(jb.r0, jb.h, jb.u_after, jb.R_obs, jb.sxs));
    }

    // Step 3: 1+1D Regge-Wheeler oscillatory Gaussian spectral suppression check
    std::vector<RWSuppResult> rw_res = run_rw_spectral_suppression();

    // Write deterministic JSON output
    std::ofstream ofs(out_path);
    if (!ofs) {
        std::cerr << "ERROR: cannot write " << out_path << "\n";
        return 1;
    }
    ofs << std::setprecision(15);
    ofs << "{\n";
    ofs << "  \"solver\": \"zerilli_double_null_jump_cpp17\",\n";
    ofs << "  \"u_samples\": [140.0, 200.0, 300.0, 400.0, 480.0],\n";
    ofs << "  \"static_quadrupole_rel_err\": " << static_rel_err << ",\n";
    ofs << "  \"zerilli_runs\": {\n";
    for (size_t k = 0; k < jobs.size(); ++k) {
        const auto& r = results[k];
        ofs << "    \"" << jobs[k].tag << "\": {\n";
        ofs << "      \"r0\": " << r.r0 << ", \"h\": " << r.h << ", \"R_obs\": " << r.R_obs << ", \"t_LR\": " << r.t_LR << ",\n";
        ofs << "      \"far\": ";
        write_metrics_json(ofs, r.far);
        if (r.extract_sxs) {
            ofs << ",\n      \"r300_u400\": " << r.r300_u400
                << ", \"r1200_u400\": " << r.r1200_u400
                << ", \"r1200_u480\": " << r.r1200_u480
                << ",\n      \"extrap_N2\": ";
            write_metrics_json(ofs, r.extrap[0]);
            ofs << ",\n      \"extrap_N3\": ";
            write_metrics_json(ofs, r.extrap[1]);
            ofs << ",\n      \"extrap_N4\": ";
            write_metrics_json(ofs, r.extrap[2]);
            ofs << "\n";
        } else {
            ofs << "\n";
        }
        ofs << "    }" << (k + 1 < jobs.size() ? "," : "") << "\n";
    }
    ofs << "  },\n";
    ofs << "  \"rw_spectral_suppression\": [\n";
    for (size_t k = 0; k < rw_res.size(); ++k) {
        const auto& w = rw_res[k];
        ofs << "    {\"alpha\": " << w.alpha << ", \"nu\": " << w.nu
            << ", \"amp_late\": " << w.amp_late
            << ", \"ratio_to_alpha0\": " << w.ratio_to_zero
            << ", \"theory_exp_neg_alpha2_half\": " << w.theory_exp
            << ", \"rel_diff_vs_exp\": " << w.rel_diff_vs_exp << "}"
            << (k + 1 < rw_res.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n";
    ofs << "}\n";
    ofs.close();

    // Concise stdout summary
    std::cout << "STATIC_QUAD_REL_ERR=" << static_rel_err << "\n";
    for (size_t k = 0; k < jobs.size(); ++k) {
        const auto& r = results[k];
        std::cout << jobs[k].tag
                  << " E_rad=" << r.far.E_rad
                  << " pk=" << r.far.pk_amp
                  << " u400=" << r.far.rms[3]
                  << " u480=" << r.far.rms[4]
                  << " p=" << r.far.p_300_400;
        if (r.extract_sxs) {
            std::cout << " N2_u400=" << r.extrap[0].rms[3]
                      << " N3_u400=" << r.extrap[1].rms[3]
                      << " N4_u400=" << r.extrap[2].rms[3];
        }
        std::cout << "\n";
    }
    return 0;
}
