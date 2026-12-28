// uvir_ew.cpp — Independent C++17 numerical suite for PC-1986
// ("Relevance of quantum-gravitational UV/IR mixing to stabilizing the electroweak scale")
//
// Deterministic single-threaded computation emitting JSON datasets into data/:
//   1. data/slurm_add_ckn.json         : D=4+n ADD-CKN phase table, M_D^{cross}, M_D^{nat},
//                                        Higgs-width self-consistent fixed points & stability.
//   2. data/slurm_threshold_dos.json   : Hard-cutoff (mu_IR, Lambda) and Blinov-Draper
//                                        depleted-DOS 1-loop Higgs mass-squared quadrature.
//   3. data/slurm_classicalizer.json   : P(X) cubic profile, c_0, x_0, both BCs, a=zeta,
//                                        a=zeta^alpha, a_p=p*Ein(zeta), f_p=(1+c_p*zeta)^p,
//                                        and RK4 ODE for K(zeta,X) = X - f(zeta) X^2.
//   4. data/slurm_wgc_bg.json          : WGC scalar/fermionic Barbieri-Giudice scan,
//                                        constrained optimum, and magnetic scale trade-off.
//
// Compile: g++ -O2 -std=c++17 -Wall -Wextra -Werror -o uvir_ew uvir_ew.cpp

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;
// Physical constants (PDG 2022/2024 values in GeV units)
constexpr double M_PL_RED = 2.435363195461419e18;   // M_Pl / sqrt(8 pi) [GeV]
constexpr double M_PL_FULL = 1.2208901286e19;       // G_N^{-1/2} [GeV]
constexpr double V_EW = 246.219650794;              // (sqrt(2) G_F)^{-1/2} [GeV]
constexpr double M_H_OBS = 125.25;                  // [GeV]
constexpr double M_W = 80.377;                      // [GeV]
constexpr double M_Z = 91.1876;                     // [GeV]
constexpr double M_B_REF = 2.79;                   // m_b(m_H) [GeV] reference running mass
constexpr double GAMMA_H_PDG = 4.07e-3;             // [GeV] (SM prediction for 125 GeV Higgs)
constexpr double GAMMA_H_KP = 4.0e-3;               // [GeV] (2209.03305v2 Eq. (4))
constexpr double G_F = 1.1663787e-5;                // [GeV^{-2}]
constexpr double G_STAR_SM = 106.75;
constexpr double HBAR_C_GEV_M = 1.973269804e-16;    // [GeV * m]

// Zeta function values for integer s >= 2 (high-precision doubles)
double zeta_int(int s) {
    double sum = 0.0;
    // Converges to machine precision rapidly for s >= 3; use Euler-Maclaurin for s=2
    if (s == 2) return PI * PI / 6.0;
    if (s == 4) return PI * PI * PI * PI / 90.0;
    if (s == 6) return std::pow(PI, 6) / 945.0;
    if (s == 8) return std::pow(PI, 8) / 9450.0;
    if (s == 10) return std::pow(PI, 10) / 93555.0;
    for (int k = 1; k <= 200000; ++k) {
        double term = std::pow(static_cast<double>(k), -s);
        sum += term;
        if (term < 1e-18 * sum) break;
    }
    return sum;
}

double omega_sphere(int k) {
    // Area of unit S^k embedded in R^{k+1}: 2 pi^{(k+1)/2} / Gamma((k+1)/2)
    return 2.0 * std::pow(PI, 0.5 * (k + 1)) / std::tgamma(0.5 * (k + 1));
}

double rho_th_coeff(int d) {
    // Bosonic thermal energy density per 1 dof: rho = kappa_E_th(d) * T^{d+1}
    return omega_sphere(d - 1) / std::pow(2.0 * PI, d) * std::tgamma(d + 1.0) * zeta_int(d + 1);
}

double s_th_coeff(int d) {
    // Bosonic thermal entropy density per 1 dof: s = kappa_S_th(d) * T^d
    return (static_cast<double>(d + 1) / d) * rho_th_coeff(d);
}

double rho_zpe_coeff(int d) {
    // Bosonic zero-point energy density with hard d-momentum cutoff Lambda
    return 0.5 * omega_sphere(d - 1) / std::pow(2.0 * PI, d) / (d + 1.0);
}

// Gauss-Legendre rule on [-1, 1] of order N (computed via Newton on P_N)
void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(n);
    w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int iter = 0; iter < 100; ++iter) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wi;
        w[n - 1 - i] = wi;
    }
}

template <typename F>
double gl_integrate(F&& f, double a, double b, int panels, int order = 16) {
    static std::vector<double> x, w;
    if (static_cast<int>(x.size()) != order) gauss_legendre(order, x, w);
    double h = (b - a) / panels;
    double total = 0.0;
    for (int p = 0; p < panels; ++p) {
        double c = a + (p + 0.5) * h;
        double half = 0.5 * h;
        double sub = 0.0;
        for (int i = 0; i < order; ++i) {
            sub += w[i] * f(c + half * x[i]);
        }
        total += half * sub;
    }
    return total;
}

std::string json_num(double v) {
    if (!std::isfinite(v)) return "null";
    std::ostringstream oss;
    oss << std::setprecision(17) << v;
    return oss.str();
}

// ============================================================================
// Module 1: D = 4 + n ADD-CKN phase diagram & Higgs-width fixed points
// ============================================================================

double ckn_lambda_bulk_regime1(int n, double M_D, double L_ir, double g_star, bool use_zpe) {
    int d = 3 + n;
    double om = omega_sphere(n + 2);
    double kE = g_star * (use_zpe ? rho_zpe_coeff(d) : rho_th_coeff(d));
    double cE = std::pow(0.5 * (n + 2) * om / kE, 1.0 / (n + 4));
    return cE * M_D * std::pow(M_D * L_ir, -2.0 / (n + 4));
}

double ckn_lambda_bulk_regime2a(int n, double M_D, double L_ir, double g_star, bool use_zpe) {
    int d = 3 + n;
    double kE = g_star * (use_zpe ? rho_zpe_coeff(d) : rho_th_coeff(d));
    double cE = std::pow(4.0 * PI / kE, 1.0 / (n + 4));
    return cE * M_D * std::pow(M_D * L_ir, -2.0 / (n + 4));
}

double ckn_lambda_4d(double L_ir, double g_star, bool use_zpe) {
    double kE = g_star * (use_zpe ? rho_zpe_coeff(3) : rho_th_coeff(3));
    double cE = std::pow(4.0 * PI / kE, 0.25);
    return cE * std::sqrt(M_PL_RED / L_ir);
}

double ckn_lambda_brane_regime1(int n, double M_D, double L_ir, double g_star, bool use_zpe) {
    double om = omega_sphere(n + 2);
    double kE = g_star * (use_zpe ? rho_zpe_coeff(3) : rho_th_coeff(3));
    double cE = std::pow(0.5 * (n + 2) * om / kE, 0.25);
    return cE * M_D * std::pow(M_D * L_ir, 0.25 * (n - 2));
}

double ckn_entropy_bulk_regime1(int n, double M_D, double L_ir, double g_star) {
    int d = 3 + n;
    double om = omega_sphere(n + 2);
    double kS = g_star * s_th_coeff(d);
    double cS = std::pow(2.0 * PI * om / kS, 1.0 / (n + 3));
    return cS * M_D * std::pow(M_D * L_ir, -1.0 / (n + 3));
}

double ckn_entropy_brane_regime1(int n, double M_D, double L_ir, double g_star) {
    double om = omega_sphere(n + 2);
    double kS = g_star * s_th_coeff(3);
    double cS = std::pow(2.0 * PI * om / kS, 1.0 / 3.0);
    return cS * M_D * std::pow(M_D * L_ir, (n - 1.0) / 3.0);
}

double add_radius(int n, double M_D) {
    // M_Pl_red^2 = M_D^{2+n} (2 pi R)^n
    return (1.0 / (2.0 * PI * M_D)) * std::pow(M_PL_RED / M_D, 2.0 / n);
}

struct BulkRegimeInfo {
    std::string regime;
    double lam_act;
    double R;
    double R_inv;
    double L_over_R;
    double lam_IIa_times_R;
    double lam_4d_times_R;
    double lam_act_over_MD;
    bool near_crossover;
};

BulkRegimeInfo eval_bulk_regime(int n, double M_D, double L_ir, double g_star, bool use_zpe) {
    BulkRegimeInfo info{};
    double lam4d = ckn_lambda_4d(L_ir, g_star, use_zpe);
    if (n == 0) {
        info.regime = "4D_IIb";
        info.lam_act = lam4d;
        info.R = 0.0;
        info.R_inv = 0.0;
        info.L_over_R = 0.0;
        info.lam_IIa_times_R = 0.0;
        info.lam_4d_times_R = 0.0;
        info.lam_act_over_MD = lam4d / M_PL_RED;
        info.near_crossover = false;
        return info;
    }
    double R = add_radius(n, M_D);
    double R_inv = 1.0 / R;
    double lam1 = ckn_lambda_bulk_regime1(n, M_D, L_ir, g_star, use_zpe);
    double lam2a = ckn_lambda_bulk_regime2a(n, M_D, L_ir, g_star, use_zpe);
    info.R = R;
    info.R_inv = R_inv;
    info.L_over_R = L_ir / R;
    info.lam_IIa_times_R = lam2a * R;
    info.lam_4d_times_R = lam4d * R;
    if (L_ir < R) {
        info.regime = "I";
        info.lam_act = lam1;
        info.near_crossover = (info.L_over_R > 0.1);
    } else if (lam2a > R_inv) {
        info.regime = "IIa";
        info.lam_act = lam2a;
        info.near_crossover = (info.L_over_R < 10.0) || (info.lam_IIa_times_R < 10.0);
    } else if (lam4d <= R_inv) {
        // Valid 4D Regime IIb: returned 4D cutoff is <= first KK mass m_{KK,1} = 1/R
        info.regime = "IIb";
        info.lam_act = lam4d;
        info.near_crossover = (info.lam_4d_times_R > 0.1);
    } else {
        // Unresolved crossover gap: Lambda_IIa <= R^{-1} < Lambda_4D.
        // Withdraw the inconsistent 4D value rather than returning a cutoff above m_{KK,1}.
        info.regime = "crossover_unresolved";
        info.lam_act = std::numeric_limits<double>::quiet_NaN();
        info.near_crossover = true;
    }
    info.lam_act_over_MD = std::isfinite(info.lam_act) ? (info.lam_act / M_D) : std::numeric_limits<double>::quiet_NaN();
    return info;
}

std::vector<uint64_t> count_lattice_sq(int n, int m_max) {
    std::vector<uint64_t> dp(m_max + 1, 0), ndp(m_max + 1, 0);
    dp[0] = 1;
    int r_max = static_cast<int>(std::sqrt(static_cast<double>(m_max)));
    for (int dim = 0; dim < n; ++dim) {
        std::fill(ndp.begin(), ndp.end(), 0);
        for (int s = 0; s <= m_max; ++s) {
            if (dp[s] == 0) continue;
            uint64_t c = dp[s];
            ndp[s] += c;
            for (int j = 1; j <= r_max; ++j) {
                int s2 = s + j * j;
                if (s2 > m_max) break;
                ndp[s2] += 2 * c;
            }
        }
        dp.swap(ndp);
    }
    return dp;
}

double bose_kk_shell(double a) {
    // int_0^inf x^2 sqrt(x^2+a^2) / (exp(sqrt(x^2+a^2)) - 1) dx
    // With u = sqrt(x^2+a^2) - a = t^2 (smooth C^inf integrand at t=0):
    if (a == 0.0) return std::pow(PI, 4) / 15.0;
    if (a > 50.0) return 0.0;
    double tmax = std::sqrt(std::max(1.0, 50.0 - a));
    auto f = [a](double t) {
        double u = t * t;
        double e = u + a;
        if (e > 700.0) return 0.0;
        double denom = (e > 40.0) ? std::exp(e) : std::expm1(e);
        return 2.0 * u * std::sqrt(u + 2.0 * a) * e * e / denom;
    };
    return gl_integrate(f, 0.0, tmax, 8, 16);
}

double solve_discrete_kk_T(int n, double M_D, double L_ir, double g_star, int m_max) {
    // Exact thermal T^n bosonic KK sum: rho_KK(T) = (g_star T^4 / (2 pi^2)) * sum_{l in Z^n} I(|l|/(TR))
    // Solve g_star rho_KK(T) = 4 pi M_Pl_red^2 / L_ir^2 (i.e. r_{S,4}(E_KK) = L_ir).
    std::vector<uint64_t> deg = count_lattice_sq(n, m_max);
    double R = add_radius(n, M_D);
    double rhs = 4.0 * PI * M_PL_RED * M_PL_RED / (L_ir * L_ir);
    auto log_res = [&](double y) {
        double T = y / R;
        double s = 0.0;
        for (int m = 0; m <= m_max; ++m) {
            if (deg[m] == 0) continue;
            double a = std::sqrt(static_cast<double>(m)) / y;
            if (a > 50.0) break;
            s += static_cast<double>(deg[m]) * bose_kk_shell(a);
        }
        double rho = g_star * std::pow(T, 4) / (2.0 * PI * PI) * s;
        return std::log(rho / rhs);
    };
    double lo = 0.05, hi = 20.0;
    for (int it = 0; it < 80; ++it) {
        double mid = 0.5 * (lo + hi);
        if (log_res(mid) < 0.0) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi) / R;
}

struct ScaleAdmissibility {
    double M_D;
    double R_inv;
    double L_over_R;
    double lam_target_times_R;
    double lam_target_over_MD;
    std::string actual_regime;
    bool admissible;
    bool near_crossover;
};

ScaleAdmissibility eval_scale_adm(int n, double M_D, double L_ir, double lam_target, const std::string& branch, double g_star) {
    ScaleAdmissibility sa{};
    sa.M_D = M_D;
    if (n == 0) {
        sa.R_inv = M_PL_RED;
        sa.L_over_R = 0.0;
        sa.lam_target_times_R = 0.0;
        sa.lam_target_over_MD = lam_target / M_D;
        sa.actual_regime = "4D_IIb";
        sa.admissible = (branch == "4D_IIb" || branch == "I" || branch == "IIa");
        sa.near_crossover = false;
        return sa;
    }
    BulkRegimeInfo bi = eval_bulk_regime(n, M_D, L_ir, g_star, false);
    sa.R_inv = bi.R_inv;
    sa.L_over_R = bi.L_over_R;
    sa.lam_target_times_R = lam_target * bi.R;
    sa.lam_target_over_MD = lam_target / M_D;
    sa.actual_regime = bi.regime;
    if (branch == "I") {
        sa.admissible = (L_ir < bi.R);
        sa.near_crossover = sa.admissible && (bi.L_over_R > 0.1);
    } else if (branch == "IIa") {
        sa.admissible = (L_ir >= bi.R) && (lam_target > bi.R_inv);
        sa.near_crossover = sa.admissible && ((bi.L_over_R < 10.0) || (sa.lam_target_times_R < 10.0));
    } else {
        sa.admissible = (L_ir >= bi.R) && (lam_target <= bi.R_inv);
        sa.near_crossover = sa.admissible && (sa.lam_target_times_R > 0.1);
    }
    return sa;
}

struct FixedPointInfo {
    double mH_star;
    double Gamma_star;
    double L_star;
    double L_star_over_R;
    double Lam_star_times_R;
    double Lam_IIa_at_Lstar_times_R;
    double Lam_star_over_MD;
    std::string actual_regime;
    bool admissible;
    bool near_crossover;
};

FixedPointInfo eval_linear_fp(int n, double M_D, double c_gam, double kappa_loop, double cE_branch,
                              const std::string& branch, double g_star) {
    FixedPointInfo fp{};
    if (n == 0 || branch == "IIb") {
        double cE4 = std::pow(4.0 * PI / (g_star * rho_th_coeff(3)), 0.25);
        double m4 = kappa_loop * kappa_loop * cE4 * cE4 * c_gam * M_PL_RED;
        double gam4 = c_gam * m4;
        double L4 = 1.0 / gam4;
        double Lam4 = 4.0 * PI * m4;
        fp.mH_star = m4;
        fp.Gamma_star = gam4;
        fp.L_star = L4;
        if (n == 0) {
            fp.L_star_over_R = 0.0;
            fp.Lam_star_times_R = 0.0;
            fp.Lam_IIa_at_Lstar_times_R = 0.0;
            fp.Lam_star_over_MD = Lam4 / M_D;
            fp.actual_regime = "4D_IIb";
            fp.admissible = true;
            fp.near_crossover = false;
        } else {
            BulkRegimeInfo bi = eval_bulk_regime(n, M_D, L4, g_star, false);
            fp.L_star_over_R = bi.L_over_R;
            fp.Lam_star_times_R = Lam4 * bi.R;
            fp.Lam_IIa_at_Lstar_times_R = bi.lam_IIa_times_R;
            fp.Lam_star_over_MD = Lam4 / M_D;
            fp.actual_regime = bi.regime;
            fp.admissible = (bi.regime == "IIb");
            fp.near_crossover = fp.admissible && (bi.lam_IIa_times_R > 0.1);
        }
        return fp;
    }
    double m = std::pow(kappa_loop * cE_branch, static_cast<double>(n + 4) / (n + 2)) *
               std::pow(c_gam, 2.0 / (n + 2)) * M_D;
    double gam = c_gam * m;
    double L = 1.0 / gam;
    double Lam = 4.0 * PI * m;
    BulkRegimeInfo bi = eval_bulk_regime(n, M_D, L, g_star, false);
    fp.mH_star = m;
    fp.Gamma_star = gam;
    fp.L_star = L;
    fp.L_star_over_R = bi.L_over_R;
    fp.Lam_star_times_R = Lam * bi.R;
    fp.Lam_IIa_at_Lstar_times_R = bi.lam_IIa_times_R;
    fp.Lam_star_over_MD = Lam / M_D;
    fp.actual_regime = bi.regime;
    if (branch == "I") {
        fp.admissible = (L < bi.R);
        fp.near_crossover = fp.admissible && (bi.L_over_R > 0.1);
    } else {
        fp.admissible = (L >= bi.R) && (Lam > bi.R_inv);
        fp.near_crossover = fp.admissible && ((bi.L_over_R < 10.0) || (fp.Lam_star_times_R < 10.0));
    }
    return fp;
}

void write_fp_json(std::ostream& out, const FixedPointInfo& fp, const std::string& indent) {
    out << "{\n"
        << indent << "  \"mH_star_GeV\": " << json_num(fp.mH_star) << ",\n"
        << indent << "  \"Gamma_star_GeV\": " << json_num(fp.Gamma_star) << ",\n"
        << indent << "  \"L_star_GeV_inv\": " << json_num(fp.L_star) << ",\n"
        << indent << "  \"L_star_over_R\": " << json_num(fp.L_star_over_R) << ",\n"
        << indent << "  \"Lam_star_times_R\": " << json_num(fp.Lam_star_times_R) << ",\n"
        << indent << "  \"Lam_IIa_at_Lstar_times_R\": " << json_num(fp.Lam_IIa_at_Lstar_times_R) << ",\n"
        << indent << "  \"Lam_star_over_MD\": " << json_num(fp.Lam_star_over_MD) << ",\n"
        << indent << "  \"actual_regime\": \"" << fp.actual_regime << "\",\n"
        << indent << "  \"admissible\": " << (fp.admissible ? "true" : "false") << ",\n"
        << indent << "  \"near_crossover\": " << (fp.near_crossover ? "true" : "false") << "\n"
        << indent << "}";
}

void write_sa_json(std::ostream& out, const ScaleAdmissibility& sa, const std::string& indent) {
    out << "{\n"
        << indent << "  \"M_D_GeV\": " << json_num(sa.M_D) << ",\n"
        << indent << "  \"R_inv_GeV\": " << json_num(sa.R_inv) << ",\n"
        << indent << "  \"L_over_R\": " << json_num(sa.L_over_R) << ",\n"
        << indent << "  \"Lam_target_times_R\": " << json_num(sa.lam_target_times_R) << ",\n"
        << indent << "  \"Lam_target_over_MD\": " << json_num(sa.lam_target_over_MD) << ",\n"
        << indent << "  \"actual_regime\": \"" << sa.actual_regime << "\",\n"
        << indent << "  \"admissible\": " << (sa.admissible ? "true" : "false") << ",\n"
        << indent << "  \"near_crossover\": " << (sa.near_crossover ? "true" : "false") << "\n"
        << indent << "}";
}

// SM-like Higgs total width (b-bar + WW + ZZ, leading tree-level partial widths)
// Mode fixed_v=true holds v=V_EW fixed (varies lambda); fixed_v=false holds lambda=m_H_obs^2/(2 v^2) fixed (varies v).
double higgs_width(double mH, bool fixed_v) {
    // Clean exact tree-level formula with reference running mass m_b(m_H) = 2.79 GeV.
    double yb2 = 2.0 * M_B_REF * M_B_REF / (V_EW * V_EW);
    double g_bb = 0.0;
    if (mH > 2.0 * M_B_REF) {
        double beta = std::sqrt(1.0 - 4.0 * M_B_REF * M_B_REF / (mH * mH));
        g_bb = (3.0 * yb2 / (16.0 * PI)) * mH * beta * beta * beta;
    }
    double g_ww = 0.0, g_zz = 0.0;
    if (fixed_v) {
        if (mH > 2.0 * M_W) {
            double x = 4.0 * M_W * M_W / (mH * mH);
            g_ww = (G_F * mH * mH * mH / (8.0 * std::sqrt(2.0) * PI)) * std::sqrt(1.0 - x) *
                   (1.0 - x + 0.75 * x * x);
        }
        if (mH > 2.0 * M_Z) {
            double x = 4.0 * M_Z * M_Z / (mH * mH);
            g_zz = (G_F * mH * mH * mH / (16.0 * std::sqrt(2.0) * PI)) * std::sqrt(1.0 - x) *
                   (1.0 - x + 0.75 * x * x);
        }
    } else {
        // Fixed lambda_obs = m_H_obs^2 / (2 V_EW^2), v = mH / sqrt(2 lambda_obs)
        // So m_W/mH = M_W/M_H_OBS, m_Z/mH = M_Z/M_H_OBS (both > 1/2, kinematically closed on-shell!).
        // All widths scale linearly in mH: Gamma(mH) = GAMMA_H_PDG * (mH / M_H_OBS).
        return GAMMA_H_PDG * (mH / M_H_OBS);
    }
    return g_bb + g_ww + g_zz;
}

void write_add_ckn(const std::string& path) {
    std::ofstream out(path);
    out << "{\n";
    out << "  \"constants\": {\n";
    out << "    \"M_Pl_red_GeV\": " << json_num(M_PL_RED) << ",\n";
    out << "    \"M_Pl_full_GeV\": " << json_num(M_PL_FULL) << ",\n";
    out << "    \"V_EW_GeV\": " << json_num(V_EW) << ",\n";
    out << "    \"m_H_obs_GeV\": " << json_num(M_H_OBS) << ",\n";
    out << "    \"Gamma_H_PDG_GeV\": " << json_num(GAMMA_H_PDG) << ",\n";
    out << "    \"Gamma_H_KP_GeV\": " << json_num(GAMMA_H_KP) << ",\n";
    out << "    \"g_star_SM\": " << json_num(G_STAR_SM) << "\n";
    out << "  },\n";

    double L_pdg = 1.0 / GAMMA_H_PDG;
    double L_kp = 1.0 / GAMMA_H_KP;
    double M_D_ref = 1.0e9;
    double c_gam_bb = 3.0 * (2.0 * 2.79 * 2.79 / (V_EW * V_EW)) / (16.0 * PI);
    double c_gam_pdg = GAMMA_H_PDG / M_H_OBS;
    double kappa_loop = 1.0 / (4.0 * PI);

    out << "  \"n0_reference\": {\n";
    out << "    \"Lambda_4d_unit_Mred_KP\": " << json_num(std::sqrt(M_PL_RED / L_kp)) << ",\n";
    out << "    \"Lambda_4d_unit_Mfull_KP\": " << json_num(std::sqrt(M_PL_FULL / L_kp)) << ",\n";
    out << "    \"Lambda_4d_th_g1_PDG\": " << json_num(ckn_lambda_4d(L_pdg, 1.0, false)) << ",\n";
    out << "    \"Lambda_4d_th_gSM_PDG\": " << json_num(ckn_lambda_4d(L_pdg, G_STAR_SM, false)) << ",\n";
    out << "    \"Lambda_4d_zpe_g1_PDG\": " << json_num(ckn_lambda_4d(L_pdg, 1.0, true)) << ",\n";
    out << "    \"tuning_ratio_Lambda_over_MPl\": " << json_num(std::sqrt(M_PL_RED / L_kp) / M_PL_RED) << ",\n";
    out << "    \"tuning_ratio_mH2_Lambda2_over_MPl2\": " << json_num((M_PL_RED / L_kp) / (M_PL_RED * M_PL_RED)) << ",\n";
    out << "    \"Lambda_4d_over_4pi_GeV\": " << json_num(std::sqrt(M_PL_RED / L_pdg) / (4.0 * PI)) << ",\n";
    out << "    \"c_Gamma_bb_mB2p79\": " << json_num(c_gam_bb) << ",\n";
    out << "    \"c_Gamma_PDG_fixed_lambda\": " << json_num(c_gam_pdg) << ",\n";
    double nw_lo = std::log(200.0), nw_hi = std::log(1e4);
    for (int it = 0; it < 120; ++it) {
        double mid = 0.5 * (nw_lo + nw_hi);
        double mh = std::exp(mid);
        if (higgs_width(mh, true) < mh) nw_lo = mid; else nw_hi = mid;
    }
    out << "    \"mH_narrow_width_limit_GeV\": " << json_num(std::exp(0.5 * (nw_lo + nw_hi))) << "\n";
    out << "  },\n";

    out << "  \"extra_dim_table\": [\n";
    for (int n = 0; n <= 6; ++n) {
        int d = 3 + n;
        double om = omega_sphere(n + 2);
        double kE_th = rho_th_coeff(d);
        double kS_th = s_th_coeff(d);
        double kE_zpe = rho_zpe_coeff(d);
        double cE_I_g1 = std::pow(0.5 * (n + 2) * om / kE_th, 1.0 / (n + 4));
        double cE_IIa_g1 = std::pow(4.0 * PI / kE_th, 1.0 / (n + 4));
        double cS_I_g1 = std::pow(2.0 * PI * om / kS_th, 1.0 / (n + 3));

        double R_1e9 = (n == 0) ? 0.0 : add_radius(n, M_D_ref);
        double R_inv_1e9 = (n == 0) ? 0.0 : 1.0 / R_1e9;
        double R_1e9_m = R_1e9 * HBAR_C_GEV_M;

        double Lam_bulk_I_g1 = ckn_lambda_bulk_regime1(n, M_D_ref, L_pdg, 1.0, false);
        double Lam_bulk_IIa_g1 = ckn_lambda_bulk_regime2a(n, M_D_ref, L_pdg, 1.0, false);
        double Lam_bulk_IIa_gSM = ckn_lambda_bulk_regime2a(n, M_D_ref, L_pdg, G_STAR_SM, false);
        double Lam_bulk_IIa_zpe1 = ckn_lambda_bulk_regime2a(n, M_D_ref, L_pdg, 1.0, true);
        double Lam_bulk_unit = (n == 0) ? std::sqrt(M_PL_RED / L_pdg)
                                        : M_D_ref * std::pow(M_D_ref * L_pdg, -2.0 / (n + 4));
        double Lam_S_bulk_I_g1 = ckn_entropy_bulk_regime1(n, M_D_ref, L_pdg, 1.0);
        double Lam_brane_I_g1 = ckn_lambda_brane_regime1(n, M_D_ref, L_pdg, 1.0, false);
        double Lam_brane_unit = (n == 0) ? std::sqrt(M_PL_RED / L_pdg)
                                         : M_D_ref * std::pow(M_D_ref * L_pdg, 0.25 * (n - 2));
        double Lam_4d_g1 = ckn_lambda_4d(L_pdg, 1.0, false);
        double Lam_S_brane_I_g1 = ckn_entropy_brane_regime1(n, M_D_ref, L_pdg, 1.0);

        // Determine actual regime at M_D = 1e9 GeV, L_ir = L_pdg (g*=1 and g*=SM)
        BulkRegimeInfo bi_1e9 = eval_bulk_regime(n, M_D_ref, L_pdg, 1.0, false);
        BulkRegimeInfo bi_1e9_sm = eval_bulk_regime(n, M_D_ref, L_pdg, G_STAR_SM, false);
        std::string regime_bulk = bi_1e9.regime;
        double Lam_bulk_actual_g1 = bi_1e9.lam_act;
        double Lam_S_bulk_act_g1 = (n == 0) ? std::sqrt(M_PL_RED / L_pdg) :
            (bi_1e9.regime == "I" ? Lam_S_bulk_I_g1 : std::numeric_limits<double>::quiet_NaN());
        std::string regime_brane = "4D_II";
        double Lam_brane_actual_g1 = Lam_4d_g1;
        if (n > 0 && L_pdg < R_1e9) {
            regime_brane = "brane_I";
            Lam_brane_actual_g1 = Lam_brane_I_g1;
        }

        // Exact M_D_cross where R(M_D) = L_pdg:
        // (2 pi M_D L_pdg)^n = (M_Pl_red / M_D)^2  =>  M_D^{n+2} = M_Pl_red^2 / (2 pi L_pdg)^n
        double M_D_cross = (n == 0) ? M_PL_RED
                                    : std::pow(M_PL_RED * M_PL_RED / std::pow(2.0 * PI * L_pdg, n), 1.0 / (n + 2));
        double mH_jump_I_cross = (n == 0) ? std::numeric_limits<double>::quiet_NaN()
                                          : kappa_loop * ckn_lambda_bulk_regime1(n, M_D_cross, L_pdg, 1.0, false);
        double mH_jump_IIa_cross = (n == 0) ? std::numeric_limits<double>::quiet_NaN()
                                            : kappa_loop * ckn_lambda_bulk_regime2a(n, M_D_cross, L_pdg, 1.0, false);

        // Exact M_D_nat where Lambda_bulk/(4 pi) = m_H_obs (formal I, formal IIa, unit-prefactor, PDGconv, and g*=SM)
        double target_Lam = 4.0 * PI * M_H_OBS;
        double cE_I_gSM = std::pow(0.5 * (n + 2) * om / (G_STAR_SM * kE_th), 1.0 / (n + 4));
        double cE_IIa_gSM = std::pow(4.0 * PI / (G_STAR_SM * kE_th), 1.0 / (n + 4));
        double M_D_nat_I_g1 = std::pow(target_Lam / cE_I_g1 * std::pow(L_pdg, 2.0 / (n + 4)),
                                       static_cast<double>(n + 4) / (n + 2));
        double M_D_nat_IIa_g1 = std::pow(target_Lam / cE_IIa_g1 * std::pow(L_pdg, 2.0 / (n + 4)),
                                         static_cast<double>(n + 4) / (n + 2));
        double M_D_nat_unit = std::pow(target_Lam * std::pow(L_pdg, 2.0 / (n + 4)),
                                       static_cast<double>(n + 4) / (n + 2));
        double M_D_nat_I_gSM = std::pow(target_Lam / cE_I_gSM * std::pow(L_pdg, 2.0 / (n + 4)),
                                        static_cast<double>(n + 4) / (n + 2));
        double M_D_nat_IIa_gSM = std::pow(target_Lam / cE_IIa_gSM * std::pow(L_pdg, 2.0 / (n + 4)),
                                          static_cast<double>(n + 4) / (n + 2));
        double R_inv_at_nat_I = (n == 0) ? M_PL_RED : 1.0 / add_radius(n, M_D_nat_I_g1);
        double R_inv_at_nat_IIa = (n == 0) ? M_PL_RED : 1.0 / add_radius(n, M_D_nat_IIa_g1);
        double M_D_nat_PDGconv_I = M_D_nat_I_g1 * std::pow(8.0 * PI, 1.0 / (n + 2));

        ScaleAdmissibility sa_nat_I = eval_scale_adm(n, M_D_nat_I_g1, L_pdg, target_Lam, "I", 1.0);
        ScaleAdmissibility sa_nat_IIa = eval_scale_adm(n, M_D_nat_IIa_g1, L_pdg, target_Lam, "IIa", 1.0);
        ScaleAdmissibility sa_nat_I_gSM = eval_scale_adm(n, M_D_nat_I_gSM, L_pdg, target_Lam, "I", G_STAR_SM);
        ScaleAdmissibility sa_nat_IIa_gSM = eval_scale_adm(n, M_D_nat_IIa_gSM, L_pdg, target_Lam, "IIa", G_STAR_SM);
        std::string nat_act_regime = sa_nat_I.admissible ? "I" : (sa_nat_IIa.admissible ? "IIa" : "none");
        double M_D_nat_act_g1 = sa_nat_I.admissible ? M_D_nat_I_g1 : (sa_nat_IIa.admissible ? M_D_nat_IIa_g1 : std::numeric_limits<double>::quiet_NaN());

        // Self-consistent Higgs-width fixed points on fixed-lambda (linear) branch:
        // Evaluate formal I, formal IIa, formal IIb/4D, checking each using its OWN lifetime L* = 1 / Gamma_H(mH*)!
        FixedPointInfo fp_pdg_1e9_I = eval_linear_fp(n, M_D_ref, c_gam_pdg, kappa_loop, cE_I_g1, "I", 1.0);
        FixedPointInfo fp_pdg_1e9_IIa = eval_linear_fp(n, M_D_ref, c_gam_pdg, kappa_loop, cE_IIa_g1, "IIa", 1.0);
        FixedPointInfo fp_pdg_1e9_IIb = eval_linear_fp(n, M_D_ref, c_gam_pdg, kappa_loop, cE_IIa_g1, "IIb", 1.0);
        FixedPointInfo fp_bb_1e9_I = eval_linear_fp(n, M_D_ref, c_gam_bb, kappa_loop, cE_I_g1, "I", 1.0);
        FixedPointInfo fp_bb_1e9_IIa = eval_linear_fp(n, M_D_ref, c_gam_bb, kappa_loop, cE_IIa_g1, "IIa", 1.0);
        FixedPointInfo fp_bb_1e9_IIb = eval_linear_fp(n, M_D_ref, c_gam_bb, kappa_loop, cE_IIa_g1, "IIb", 1.0);
        FixedPointInfo fp_bb_MPl_I = eval_linear_fp(n, M_PL_RED, c_gam_bb, kappa_loop, cE_I_g1, "I", 1.0);
        FixedPointInfo fp_bb_MPl_IIa = eval_linear_fp(n, M_PL_RED, c_gam_bb, kappa_loop, cE_IIa_g1, "IIa", 1.0);
        FixedPointInfo fp_bb_MPl_IIb = eval_linear_fp(n, M_PL_RED, c_gam_bb, kappa_loop, cE_IIa_g1, "IIb", 1.0);

        double mH_star_bb_MPl = fp_bb_MPl_I.mH_star;
        double mH_star_bb_1e9 = fp_bb_1e9_I.mH_star;
        double mH_star_pdg_1e9 = fp_pdg_1e9_I.mH_star;
        double mH_star_unit_1e9 = std::pow(kappa_loop, static_cast<double>(n + 4) / (n + 2)) *
                                  std::pow(c_gam_pdg, 2.0 / (n + 2)) * M_D_ref;
        double gamma_bb = 2.0 / (n + 4);
        double gamma_ww = 6.0 / (n + 4);

        // Numerical root of mH - kappa_loop * Lambda_bulk_actual(M_D_ref, 1/higgs_width(mH, true)) = 0
        // (piecewise admissible across I / IIa / IIb using each mH's own lifetime L(mH) = 1/Gamma_H(mH)!)
        // Points falling in crossover_unresolved (Lambda_IIa <= R^{-1} < Lambda_4D) are skipped & flagged.
        double mH_fp_ww = std::numeric_limits<double>::quiet_NaN();
        double deriv_fp_ww = std::numeric_limits<double>::quiet_NaN();
        std::string reg_fp_ww = "none";
        bool ww_saw_unresolved = false;
        auto f_res = [&](double lm) {
            double mh = std::exp(lm);
            double gam = higgs_width(mh, true);
            BulkRegimeInfo b = eval_bulk_regime(n, M_D_ref, 1.0 / gam, 1.0, false);
            if (!std::isfinite(b.lam_act)) return std::numeric_limits<double>::quiet_NaN();
            double F = kappa_loop * b.lam_act;
            return std::log(F) - lm;
        };
        double prev_lm = std::log(165.0);
        double prev_v = f_res(prev_lm);
        double ww_min_res = std::numeric_limits<double>::infinity();
        double ww_max_res = -std::numeric_limits<double>::infinity();
        if (std::isfinite(prev_v)) {
            ww_min_res = ww_max_res = prev_v;
        } else {
            ww_saw_unresolved = true;
        }
        for (int i = 1; i <= 2000; ++i) {
            double lm = std::log(165.0) + i * (std::log(1e12) - std::log(165.0)) / 2000.0;
            double v = f_res(lm);
            if (!std::isfinite(v)) {
                ww_saw_unresolved = true;
                prev_lm = lm;
                prev_v = v;
                continue;
            }
            ww_min_res = std::min(ww_min_res, v);
            ww_max_res = std::max(ww_max_res, v);
            if (std::isfinite(prev_v) && prev_v * v < 0.0) {
                double lo = prev_lm, hi = lm, vlo = prev_v;
                for (int it = 0; it < 100; ++it) {
                    double mid = 0.5 * (lo + hi);
                    double vm = f_res(mid);
                    if (!std::isfinite(vm)) break;
                    if (vlo * vm <= 0.0) {
                        hi = mid;
                    } else {
                        lo = mid;
                        vlo = vm;
                    }
                }
                double lm_root = 0.5 * (lo + hi);
                mH_fp_ww = std::exp(lm_root);
                reg_fp_ww = eval_bulk_regime(n, M_D_ref, 1.0 / higgs_width(mH_fp_ww, true), 1.0, false).regime;
                double eps = 1e-6;
                deriv_fp_ww = 1.0 + (f_res(lm_root + eps) - f_res(lm_root - eps)) / (2.0 * eps);
                break;
            }
            prev_lm = lm;
            prev_v = v;
        }

        // Fixed-point check at M_D = 1e9 for fixed_v=false using the ADMISSIBLE branch
        const FixedPointInfo& fp_pdg_adm = fp_pdg_1e9_I.admissible ? fp_pdg_1e9_I :
                                           (fp_pdg_1e9_IIa.admissible ? fp_pdg_1e9_IIa : fp_pdg_1e9_IIb);
        double lam_chk = eval_bulk_regime(n, M_D_ref, fp_pdg_adm.L_star, 1.0, false).lam_act;
        double rel_err_fp_lin = (fp_pdg_adm.admissible && std::isfinite(lam_chk))
            ? std::abs(fp_pdg_adm.mH_star - kappa_loop * lam_chk) / fp_pdg_adm.mH_star
            : std::numeric_limits<double>::quiet_NaN();
        (void)Lam_S_bulk_act_g1;
        // Discrete T^6 KK tower thermal sum solution for n=6, M_D=1e9 GeV (both g*=1 and g*=SM)
        double Lam_disc_kk_g1 = (n == 6) ? solve_discrete_kk_T(6, M_D_ref, L_pdg, 1.0, 1200) : std::numeric_limits<double>::quiet_NaN();
        double Lam_disc_kk_gSM = (n == 6) ? solve_discrete_kk_T(6, M_D_ref, L_pdg, G_STAR_SM, 1200) : std::numeric_limits<double>::quiet_NaN();

        out << "    {\n";
        out << "      \"n\": " << n << ",\n";
        out << "      \"d_space\": " << d << ",\n";
        out << "      \"Omega_n_plus_2\": " << json_num(om) << ",\n";
        out << "      \"kappa_E_th\": " << json_num(kE_th) << ",\n";
        out << "      \"kappa_S_th\": " << json_num(kS_th) << ",\n";
        out << "      \"kappa_E_zpe\": " << json_num(kE_zpe) << ",\n";
        out << "      \"cE_bulk_I_g1\": " << json_num(cE_I_g1) << ",\n";
        out << "      \"cE_bulk_IIa_g1\": " << json_num(cE_IIa_g1) << ",\n";
        out << "      \"cS_bulk_I_g1\": " << json_num(cS_I_g1) << ",\n";
        out << "      \"R_at_1e9_GeV_inv\": " << json_num(R_1e9) << ",\n";
        out << "      \"R_inv_at_1e9_GeV\": " << json_num(R_inv_1e9) << ",\n";
        out << "      \"R_at_1e9_meters\": " << json_num(R_1e9_m) << ",\n";
        out << "      \"regime_bulk_1e9\": \"" << regime_bulk << "\",\n";
        out << "      \"regime_bulk_gSM_1e9\": \"" << bi_1e9_sm.regime << "\",\n";
        out << "      \"L_over_R_1e9\": " << json_num(bi_1e9.L_over_R) << ",\n";
        out << "      \"Lam_bulk_act_times_R_1e9\": " << json_num(bi_1e9.lam_act * bi_1e9.R) << ",\n";
        out << "      \"Lam_bulk_4d_times_R_g1_1e9\": " << json_num(bi_1e9.lam_4d_times_R) << ",\n";
        out << "      \"Lam_bulk_4d_times_R_gSM_1e9\": " << json_num(bi_1e9_sm.lam_4d_times_R) << ",\n";
        out << "      \"Lam_bulk_act_over_MD_1e9\": " << json_num(bi_1e9.lam_act_over_MD) << ",\n";
        out << "      \"near_crossover_1e9\": " << (bi_1e9.near_crossover ? "true" : "false") << ",\n";
        out << "      \"Lambda_bulk_actual_gSM_1e9\": " << json_num(bi_1e9_sm.lam_act) << ",\n";
        out << "      \"Lambda_bulk_disc_KK_g1_1e9\": " << json_num(Lam_disc_kk_g1) << ",\n";
        out << "      \"Lambda_bulk_disc_KK_gSM_1e9\": " << json_num(Lam_disc_kk_gSM) << ",\n";
        out << "      \"disc_KK_times_R_gSM_1e9\": " << json_num((n == 6) ? Lam_disc_kk_gSM * R_1e9 : std::numeric_limits<double>::quiet_NaN()) << ",\n";
        out << "      \"regime_brane_1e9\": \"" << regime_brane << "\",\n";
        out << "      \"Lambda_bulk_I_g1_1e9\": " << json_num(Lam_bulk_I_g1) << ",\n";
        out << "      \"Lambda_bulk_IIa_g1_1e9\": " << json_num(Lam_bulk_IIa_g1) << ",\n";
        out << "      \"Lambda_bulk_IIa_gSM_1e9\": " << json_num(Lam_bulk_IIa_gSM) << ",\n";
        out << "      \"Lambda_bulk_IIa_zpe1_1e9\": " << json_num(Lam_bulk_IIa_zpe1) << ",\n";
        out << "      \"Lambda_bulk_unit_1e9\": " << json_num(Lam_bulk_unit) << ",\n";
        out << "      \"Lambda_bulk_actual_g1_1e9\": " << json_num(Lam_bulk_actual_g1) << ",\n";
        out << "      \"Lambda_S_bulk_I_g1_1e9\": " << json_num(Lam_S_bulk_I_g1) << ",\n";
        out << "      \"Lambda_brane_I_g1_1e9\": " << json_num(Lam_brane_I_g1) << ",\n";
        out << "      \"Lambda_brane_unit_1e9\": " << json_num(Lam_brane_unit) << ",\n";
        out << "      \"Lambda_brane_actual_g1_1e9\": " << json_num(Lam_brane_actual_g1) << ",\n";
        out << "      \"Lambda_S_brane_I_g1_1e9\": " << json_num(Lam_S_brane_I_g1) << ",\n";
        out << "      \"M_D_cross_GeV\": " << json_num(M_D_cross) << ",\n";
        out << "      \"mH_jump_I_cross_GeV\": " << json_num(mH_jump_I_cross) << ",\n";
        out << "      \"mH_jump_IIa_cross_GeV\": " << json_num(mH_jump_IIa_cross) << ",\n";
        out << "      \"M_D_nat_I_g1_GeV\": " << json_num(M_D_nat_I_g1) << ",\n";
        out << "      \"M_D_nat_IIa_g1_GeV\": " << json_num(M_D_nat_IIa_g1) << ",\n";
        out << "      \"M_D_nat_act_g1_GeV\": " << json_num(M_D_nat_act_g1) << ",\n";
        out << "      \"regime_nat_act_g1\": \"" << nat_act_regime << "\",\n";
        out << "      \"M_D_nat_unit_GeV\": " << json_num(M_D_nat_unit) << ",\n";
        out << "      \"M_D_nat_PDGconv_I_GeV\": " << json_num(M_D_nat_PDGconv_I) << ",\n";
        out << "      \"R_inv_at_nat_I_GeV\": " << json_num(R_inv_at_nat_I) << ",\n";
        out << "      \"R_inv_at_nat_IIa_GeV\": " << json_num(R_inv_at_nat_IIa) << ",\n";
        out << "      \"nat_I_g1_adm\": "; write_sa_json(out, sa_nat_I, "      "); out << ",\n";
        out << "      \"nat_IIa_g1_adm\": "; write_sa_json(out, sa_nat_IIa, "      "); out << ",\n";
        out << "      \"nat_I_gSM_adm\": "; write_sa_json(out, sa_nat_I_gSM, "      "); out << ",\n";
        out << "      \"nat_IIa_gSM_adm\": "; write_sa_json(out, sa_nat_IIa_gSM, "      "); out << ",\n";
        out << "      \"mH_star_bb_MPl_GeV\": " << json_num(mH_star_bb_MPl) << ",\n";
        out << "      \"mH_star_bb_1e9_GeV\": " << json_num(mH_star_bb_1e9) << ",\n";
        out << "      \"mH_star_pdg_1e9_GeV\": " << json_num(mH_star_pdg_1e9) << ",\n";
        out << "      \"mH_star_unit_1e9_GeV\": " << json_num(mH_star_unit_1e9) << ",\n";
        out << "      \"fp_pdg_1e9_I\": "; write_fp_json(out, fp_pdg_1e9_I, "      "); out << ",\n";
        out << "      \"fp_pdg_1e9_IIa\": "; write_fp_json(out, fp_pdg_1e9_IIa, "      "); out << ",\n";
        out << "      \"fp_pdg_1e9_IIb\": "; write_fp_json(out, fp_pdg_1e9_IIb, "      "); out << ",\n";
        out << "      \"fp_bb_1e9_I\": "; write_fp_json(out, fp_bb_1e9_I, "      "); out << ",\n";
        out << "      \"fp_bb_1e9_IIa\": "; write_fp_json(out, fp_bb_1e9_IIa, "      "); out << ",\n";
        out << "      \"fp_bb_1e9_IIb\": "; write_fp_json(out, fp_bb_1e9_IIb, "      "); out << ",\n";
        out << "      \"fp_bb_MPl_I\": "; write_fp_json(out, fp_bb_MPl_I, "      "); out << ",\n";
        out << "      \"fp_bb_MPl_IIa\": "; write_fp_json(out, fp_bb_MPl_IIa, "      "); out << ",\n";
        out << "      \"fp_bb_MPl_IIb\": "; write_fp_json(out, fp_bb_MPl_IIb, "      "); out << ",\n";
        out << "      \"fp_lin_rel_err\": " << json_num(rel_err_fp_lin) << ",\n";
        out << "      \"gamma_bb\": " << json_num(gamma_bb) << ",\n";
        out << "      \"gamma_ww_asymp\": " << json_num(gamma_ww) << ",\n";
        out << "      \"mH_fp_ww_fixed_v_1e9\": " << json_num(mH_fp_ww) << ",\n";
        out << "      \"regime_fp_ww_fixed_v_1e9\": \"" << reg_fp_ww << "\",\n";
        out << "      \"deriv_fp_ww_fixed_v_1e9\": " << json_num(deriv_fp_ww) << ",\n";
        out << "      \"ww_fixed_v_min_log_res\": " << json_num(ww_min_res) << ",\n";
        out << "      \"ww_fixed_v_max_log_res\": " << json_num(ww_max_res) << ",\n";
        out << "      \"ww_saw_crossover_unresolved\": " << (ww_saw_unresolved ? "true" : "false") << "\n";
        out << "    }" << (n < 6 ? "," : "") << "\n";
    }
    out << "  ]\n";
    out << "}\n";
}

// ============================================================================
// Module 2: Heavy-sector 1-loop threshold & Blinov-Draper depleted DOS
// ============================================================================

double hard_cutoff_4d(double mu_ir, double lam_uv, double M) {
    // Cancel-free evaluation of int_{mu^2}^{lam^2} k^2 dk^2 / (k^2 + M^2)
    // = (lam^2 - mu^2) - M^2 * ln((lam^2 + M^2) / (mu^2 + M^2))
    double a = lam_uv * lam_uv - mu_ir * mu_ir;
    double b = mu_ir * mu_ir + M * M;
    double u = a / b;
    if (std::abs(u) < 1e-2) {
        double diff = 0.0;
        double pow_u = u * u;
        for (int k = 2; k <= 30; ++k) {
            double term = ((k % 2 == 0) ? 1.0 : -1.0) * pow_u / k;
            diff += term;
            if (std::abs(term) < 1e-18 * std::abs(diff)) break;
            pow_u *= u;
        }
        return b * diff + mu_ir * mu_ir * std::log1p(u);
    }
    return a - M * M * std::log1p(u);
}

double dos_part1_exact(double x) {
    // int_0^1 u^2 / sqrt(u^2 + x^2) du (cancel-free for both small and large x)
    if (x == 0.0) return 0.5;
    if (x > 5.0) {
        double inv_x2 = 1.0 / (x * x);
        double ck = 1.0;
        double sum = ck / 3.0;
        double xp = 1.0;
        for (int k = 1; k <= 25; ++k) {
            ck *= -(2.0 * k - 1.0) / (2.0 * k);
            xp *= inv_x2;
            double term = ck * xp / (2.0 * k + 3.0);
            sum += term;
            if (std::abs(term) < 1e-18 * std::abs(sum)) break;
        }
        return sum / x;
    }
    return 0.5 * (std::sqrt(1.0 + x * x) - x * x * std::asinh(1.0 / x));
}

double dos_integral_ratio(double x, double n, double Mp_over_ehat) {
    // Dimensionless J(x; n) = (1/ehat^2) * [ int_0^ehat e^2/sqrt(e^2+M^2) de + ehat^{3n} int_ehat^{Mp} e^{2-3n}/sqrt(e^2+M^2) de ]
    // with x = M / ehat.
    // Part 1: int_0^1 u^2 / sqrt(u^2 + x^2) du (exact elementary formula!)
    double part1 = dos_part1_exact(x);
    // Part 2: int_1^{Mp/ehat} u^{2-3n} / sqrt(u^2 + x^2) du
    // Change variable t = u^{-(3n-2)} so u = t^{-1/(3n-2)}, or log-variable s = ln(u) for smooth quadrature
    double smax = std::log(Mp_over_ehat);
    // Split at s = log(max(1, 5x)) if in range for rock-solid accuracy across huge x
    auto integrand = [n, x](double s) {
        double u = std::exp(s);
        // u^{3-3n} / sqrt(u^2 + x^2)
        if (x > 1e6 * u) {
            return std::exp((3.0 - 3.0 * n) * s) / x / std::sqrt(1.0 + (u / x) * (u / x));
        }
        return std::exp((2.0 - 3.0 * n) * s) / std::sqrt(1.0 + (x / u) * (x / u));
    };
    double part2 = 0.0;
    std::vector<double> knots = {0.0};
    for (double val : {1.0, 10.0, 100.0, 1e4, 1e6, 1e8, 1e10}) {
        if (val > 0.0 && val < smax) knots.push_back(val);
    }
    if (x > 1.0) {
        double sx = std::log(x);
        if (sx > 0.0 && sx < smax) knots.push_back(sx);
        if (sx + 2.0 < smax) knots.push_back(sx + 2.0);
    }
    knots.push_back(smax);
    std::sort(knots.begin(), knots.end());
    for (size_t i = 0; i + 1 < knots.size(); ++i) {
        if (knots[i + 1] - knots[i] < 1e-14) continue;
        part2 += gl_integrate(integrand, knots[i], knots[i + 1], 16, 16);
    }
    return part1 + part2;
}

double dos_exact_n2_inf(double x) {
    // Exact closed form for n=2, Mp -> infinity:
    // Part 1: 0.5*(sqrt(1+x^2) - x^2 asinh(1/x))
    // Part 2: int_1^inf u^{-4} / sqrt(u^2 + x^2) du
    // Substitute u = x sinh(t) or t = 1/u: int_0^1 t^3 / sqrt(1 + x^2 t^2) dt
    // Let w = sqrt(1 + x^2 t^2), w^2 = 1 + x^2 t^2, t^2 = (w^2-1)/x^2, t dt = w dw / x^2
    // => (1/x^4) int_1^{sqrt(1+x^2)} (w^2 - 1) dw = [w^3/3 - w]_1^{sqrt(1+x^2)} / x^4
    // = (sqrt(1+x^2) * (x^2 - 2) + 2) / (3 x^4)
    if (x == 0.0) return 0.75; // 1/2 + 1/4 = 3/4 = 3n/(2(3n-2)) at n=2
    double part1 = dos_part1_exact(x);
    double part2;
    if (x < 0.25) {
        // Cancel-free binomial series for int_0^1 t^3 / sqrt(1 + x^2 t^2) dt
        double x2 = x * x;
        double ck = 1.0;
        double sum = ck / 4.0;
        double xp = 1.0;
        for (int k = 1; k <= 30; ++k) {
            ck *= -(2.0 * k - 1.0) / (2.0 * k);
            xp *= x2;
            double term = ck * xp / (2.0 * k + 4.0);
            sum += term;
            if (std::abs(term) < 1e-18 * std::abs(sum)) break;
        }
        part2 = sum;
    } else {
        double s = std::sqrt(1.0 + x * x);
        part2 = (s * (x * x - 2.0) + 2.0) / (3.0 * x * x * x * x);
    }
    return part1 + part2;
}

void write_threshold_dos(const std::string& path) {
    std::ofstream out(path);
    out << "{\n";
    double ehat_higgs = std::sqrt(M_PL_RED * GAMMA_H_PDG);
    out << "  \"ehat_higgs_n2_GeV\": " << json_num(ehat_higgs) << ",\n";
    out << "  \"delta_mH2_real_scalar_coeff_n2_GeV2\": " << json_num(0.75 / (8.0 * PI * PI) * ehat_higgs * ehat_higgs) << ",\n";
    out << "  \"M_S_decouple_v2_n2_GeV\": " << json_num((2.0 / (24.0 * PI * PI)) * std::pow(ehat_higgs, 3) / (V_EW * V_EW)) << ",\n";
    // Single-particle-energy-weighted (arXiv:2107.03530v1 Eq. (33) with epsilon = sqrt(k^2 + M_S^2), unrestricted omega_E):
    // For n=2 and ehat << M_S << M_Pl: Delta m_H^2 / k_S = (1/(60 pi^2)) * ehat^6 / M_S^4!
    double ms_ew_v2 = std::pow(std::pow(ehat_higgs, 6.0) / (60.0 * PI * PI * V_EW * V_EW), 0.25);
    out << "  \"M_S_energy_weighted_v2_n2_GeV\": " << json_num(ms_ew_v2) << ",\n";
    out << "  \"dos_spatial_momentum_note\": \"spatial-momentum weight w(k) and unrestricted omega_E are extra assumptions beyond arXiv:2107.03530 Eq. (33)\",\n";

    // Hard 4D cutoff scan at L = 1/Gamma_H_PDG (Lambda = sqrt(M_Pl_red/L) = ehat_higgs)
    std::vector<double> ms_vals = {1e2, 1e3, 1e5, 1e7, 1e8, 1e9, 1e11, 1e14, 1e18};
    out << "  \"hard_cutoff_scan\": [\n";
    for (size_t i = 0; i < ms_vals.size(); ++i) {
        double ms = ms_vals[i];
        double lam = ehat_higgs;
        double mu_ir = GAMMA_H_PDG;
        double I_fixed_ir = hard_cutoff_4d(mu_ir, lam, ms) / (32.0 * PI * PI);
        double lam_self = (ms <= M_PL_RED) ? std::sqrt(M_PL_RED * ms) : ms;
        double I_self = (ms <= M_PL_RED) ? hard_cutoff_4d(ms, lam_self, ms) / (32.0 * PI * PI) : 0.0;
        double asymp_heavy = (lam * lam * lam * lam) / (64.0 * PI * PI * ms * ms);
        out << "    {\"M_S_GeV\": " << json_num(ms)
            << ", \"dmH2_over_kS_fixed_LH\": " << json_num(I_fixed_ir)
            << ", \"dmH2_over_kS_heavy_asymp\": " << json_num(asymp_heavy)
            << ", \"Lambda_self_GeV\": " << json_num(lam_self)
            << ", \"dmH2_over_kS_self_diamond\": " << json_num(I_self)
            << "}" << (i + 1 < ms_vals.size() ? "," : "") << "\n";
    }
    out << "  ],\n";

    // Depleted DOS quadrature scan
    std::vector<double> n_vals = {1.2, 4.0 / 3.0, 1.5, 2.0, 3.0};
    std::vector<double> x_vals = {1e-4, 1e-2, 1e-1, 1.0, 1e1, 1e2, 1e4};
    double Mp_ratio = 1.0e11; // ehat ~ 1e8, M_Pl ~ 2.4e18 -> ratio ~ 2.4e10, use 1e11 for near-inf convergence
    out << "  \"dos_quadrature\": [\n";
    bool first = true;
    for (double nv : n_vals) {
        double asymp_light = 3.0 * nv / (2.0 * (3.0 * nv - 2.0));
        double asymp_heavy_coef = nv / (3.0 * (nv - 1.0));
        for (double xv : x_vals) {
            double j_num = dos_integral_ratio(xv, nv, Mp_ratio);
            double j_exact = (std::abs(nv - 2.0) < 1e-12) ? dos_exact_n2_inf(xv) : std::numeric_limits<double>::quiet_NaN();
            double rel_err = std::isfinite(j_exact) ? std::abs(j_num - j_exact) / j_exact : std::numeric_limits<double>::quiet_NaN();
            if (!first) out << ",\n";
            first = false;
            out << "    {\"n\": " << json_num(nv)
                << ", \"x_M_over_ehat\": " << json_num(xv)
                << ", \"J_num\": " << json_num(j_num)
                << ", \"J_exact_n2\": " << json_num(j_exact)
                << ", \"rel_err_n2\": " << json_num(rel_err)
                << ", \"asymp_light\": " << json_num(asymp_light)
                << ", \"asymp_heavy\": " << json_num(asymp_heavy_coef / xv)
                << "}";
        }
    }
    out << "\n  ],\n";

    // Single-particle-energy-weighted integral (n=2, epsilon = sqrt(k^2+M_S^2), unrestricted omega_E, UV cutoff epsilon <= M_Pl)
    double mp_over_eh = M_PL_RED / ehat_higgs;
    auto dos_energy_weighted_n2 = [&](double xv) {
        if (xv >= mp_over_eh) return 0.0;
        double umax = std::sqrt(mp_over_eh * mp_over_eh - xv * xv);
        double total = 0.0;
        if (xv < 1.0) {
            double u_tr = std::min(std::sqrt(1.0 - xv * xv), umax);
            total += gl_integrate([xv](double u) { return u * u / std::sqrt(u * u + xv * xv); }, 0.0, u_tr, 64, 16);
            if (umax > u_tr) {
                double s0 = std::log(u_tr), s1 = std::log(umax);
                total += gl_integrate([xv](double s) {
                    double u = std::exp(s);
                    double e2 = u * u + xv * xv;
                    return u * u * u * std::pow(e2, -3.5);
                }, s0, s1, 128, 16);
            }
        } else {
            double u_lo = std::min(1e-4 * xv, 0.5 * umax);
            total += gl_integrate([xv](double u) {
                double e2 = u * u + xv * xv;
                return u * u * std::pow(e2, -3.5);
            }, 0.0, u_lo, 32, 16);
            if (umax > u_lo) {
                double s0 = std::log(u_lo), s1 = std::log(umax);
                total += gl_integrate([xv](double s) {
                    double u = std::exp(s);
                    double e2 = u * u + xv * xv;
                    return u * u * u * std::pow(e2, -3.5);
                }, s0, s1, 128, 16);
            }
        }
        return total;
    };
    std::vector<double> x_ew = {1e-4, 0.1, 1.0, 10.0, 100.0, 1e4, 1e8};
    out << "  \"dos_energy_weighted_n2\": [\n";
    for (size_t i = 0; i < x_ew.size(); ++i) {
        double xv = x_ew[i];
        double j_ew = dos_energy_weighted_n2(xv);
        double asymp_ew = (2.0 / 15.0) * std::pow(xv, -4.0);
        out << "    {\"x_M_over_ehat\": " << json_num(xv)
            << ", \"J_eps_num\": " << json_num(j_ew)
            << ", \"asymp_heavy_2_over_15_x4\": " << json_num(asymp_ew)
            << ", \"ratio_to_asymp\": " << json_num(j_ew / asymp_ew)
            << "}" << (i + 1 < x_ew.size() ? "," : "") << "\n";
    }
    out << "  ]\n";
    out << "}\n";
}

// ============================================================================
// Module 3: P(X) & K-chameleon Higgs classicalizer numerics + ODE solver
// ============================================================================

double solve_cubic_u(double x) {
    // Unique real positive root of u^3 + u = 1/x^2 via Cardano's formula
    double q = 1.0 / (x * x);
    double d = std::sqrt(0.25 * q * q + 1.0 / 27.0);
    double u = std::cbrt(0.5 * q + d) - std::cbrt(d - 0.5 * q);
    // 2 Newton steps for full machine precision
    for (int i = 0; i < 3; ++i) {
        double f = u * u * u + u - q;
        double fp = 3.0 * u * u + 1.0;
        u -= f / fp;
    }
    return u;
}

double ein_real(double z) {
    // Ein(z) = int_0^z (1 - e^{-t})/t dt
    if (z <= 0.0) return 0.0;
    if (z <= 1.0) {
        double sum = 0.0, term = z;
        for (int k = 1; k <= 80; ++k) {
            sum += term / k;
            term *= -z / (k + 1);
            if (std::abs(term) < 1e-18) break;
        }
        return sum;
    }
    // Split into [0, 1] + [1, z] via Gauss-Legendre in log(t)
    double base = ein_real(1.0);
    double lz = std::log(z);
    int panels = std::max(8, static_cast<int>(lz * 8));
    auto f = [](double s) {
        double t = std::exp(s);
        return 1.0 - std::exp(-t);
    };
    return base + gl_integrate(f, 0.0, lz, panels, 16);
}

void write_classicalizer(const std::string& path) {
    std::ofstream out(path);
    out << "{\n";

    // Exact integral c_0 = int_0^inf u(x) dx = int_0^inf (u + u^3)^{-1/2} du
    // Transform u = tan^2(theta) => du = 2 tan(theta) sec^2(theta) dtheta
    // => 2 int_0^{pi/2} sec^2(theta) / sqrt(1 + tan^4(theta)) dtheta
    // Better: u = sinh(t) or split at u = 1:
    //   int_0^1 (u+u^3)^{-1/2} du with u = t^2 => int_0^1 2/sqrt(1+t^4) dt
    //   int_1^inf (u+u^3)^{-1/2} du with u = 1/t^2 => int_0^1 2/sqrt(1+t^4) dt
    // AMAZING symmetry: c_0 = 4 int_0^1 dt / sqrt(1 + t^4) !
    double c0_num = 4.0 * gl_integrate([](double t) { return 1.0 / std::sqrt(1.0 + t * t * t * t); }, 0.0, 1.0, 32, 16);
    double g14 = std::tgamma(0.25);
    double c0_exact = g14 * g14 / (2.0 * std::sqrt(PI));

    out << "  \"c0_quadrature\": " << json_num(c0_num) << ",\n";
    out << "  \"c0_exact_Gamma\": " << json_num(c0_exact) << ",\n";
    out << "  \"c0_rel_err\": " << json_num(std::abs(c0_num - c0_exact) / c0_exact) << ",\n";

    // Also compute int_{x0}^inf u(x) dx = c0 - int_0^{x0} u(x) dx
    // Note int_0^{x0} u(x) dx via u = 1/t^2 (t from 0 to t_max where x = (u+u^3)^{-1/2} = x0)
    auto I_from_x0 = [&](double x0) {
        double u0 = solve_cubic_u(x0);
        // int_{x0}^inf u(x) dx = int_0^{u0} (u+u^3)^{-1/2} du - x0 * u0
        // (since [x u]_{x0}^inf = -x0 u0!)
        double t0 = std::sqrt(u0);
        double integral;
        if (u0 <= 1.0) {
            integral = 2.0 * gl_integrate([](double t) { return 1.0 / std::sqrt(1.0 + t * t * t * t); }, 0.0, t0, 32, 16);
        } else {
            double half_c0 = 0.5 * c0_exact;
            double s0 = 1.0 / t0;
            integral = c0_exact - 2.0 * gl_integrate([](double s) { return 1.0 / std::sqrt(1.0 + s * s * s * s); }, 0.0, s0, 32, 16);
            (void)half_c0;
        }
        return integral - x0 * u0;
    };

    // Zero-crossing x0 where I_from_x0(x0) = v / (R_V * Lambda_*^2)
    std::vector<double> vr_vals = {1.0, 0.1, 0.01, 1e-3, 1e-6};
    out << "  \"zero_crossings\": [\n";
    for (size_t i = 0; i < vr_vals.size(); ++i) {
        double vr = vr_vals[i];
        double lo = 1e-18, hi = 1e12;
        for (int it = 0; it < 200; ++it) {
            double mid = std::exp(0.5 * (std::log(lo) + std::log(hi)));
            double val = I_from_x0(mid);
            if (val > vr) lo = mid; else hi = mid;
        }
        double x0 = std::exp(0.5 * (std::log(lo) + std::log(hi)));
        double x0_asymp = std::pow((c0_exact - vr) / 3.0, 3.0);
        out << "    {\"v_over_RV_Lam2\": " << json_num(vr)
            << ", \"x0\": " << json_num(x0)
            << ", \"x0_small_asymp\": " << json_num(x0_asymp)
            << ", \"check_residual\": " << json_num(I_from_x0(x0) - vr)
            << "}" << (i + 1 < vr_vals.size() ? "," : "") << "\n";
    }
    out << "  ],\n";

    // Profile table for E/Lambda_* = 1e8, g0 = 0.3, Lambda_A = 2 * Lambda_*, comparing:
    //   a = zeta, a = zeta^{1/3}, a = 2*Ein(zeta), f_2 = (1 + zeta)^2 (all on the positive-rho BC rho' < 0 with v/Lambda_* = 0.25)
    double E_over_L = 1.0e8;
    double RV_L = std::sqrt(E_over_L / (4.0 * PI));
    double g0 = 0.3;
    double LA_over_L = 2.0;
    double v_over_L = 0.246; // illustrative v/Lambda_* (with Lambda_* = 1 TeV)
    std::vector<double> x_grid = {1e-5, 1e-4, 1e-3, 1e-2, 0.1, 0.5, 1.0, 5.0, 50.0, 500.0};

    // Also compute exact max of (1 - e^{-z}) / sqrt(2 z)
    double lo_z = 0.5, hi_z = 2.5;
    for (int it = 0; it < 120; ++it) {
        double mid = 0.5 * (lo_z + hi_z);
        double g = (1.0 + 2.0 * mid) * std::exp(-mid) - 1.0;
        if (g > 0.0) lo_z = mid; else hi_z = mid;
    }
    double z_star = 0.5 * (lo_z + hi_z);
    double ein_peak = (1.0 - std::exp(-z_star)) / std::sqrt(2.0 * z_star);
    out << "  \"ein_zeta_star\": " << json_num(z_star) << ",\n";
    out << "  \"ein_peak_factor\": " << json_num(ein_peak) << ",\n";
    out << "  \"RV_times_Lambda_star\": " << json_num(RV_L) << ",\n";

    out << "  \"chameleon_profiles_meta\": {\"source_sign\": \"reversed_E_lt_0_rhop_lt_0\", \"boundary_condition\": \"assumed_rho_inf_eq_v\"},\n";
    out << "  \"chameleon_profiles\": [\n";
    for (size_t i = 0; i < x_grid.size(); ++i) {
        double x = x_grid[i];
        double u = solve_cubic_u(x);
        double rho_L = v_over_L + RV_L * I_from_x0(x); // positive-rho BC (mathcal{E} -> -mathcal{E})
        double r_L = x * RV_L;
        double Z_perp = 1.0 + u * u;
        double Z_r = 1.0 + 3.0 * u * u;
        double cs_r2 = Z_r / Z_perp;
        double LamB_over_L = std::sqrt(Z_perp); // transverse canonicalization
        double zeta = (rho_L * rho_L) / (2.0 * LA_over_L * LA_over_L);

        // Model A: a(zeta) = zeta (2611.30764v1 Sec 3.3.2)
        double a_lin = zeta, ap_lin = 1.0;
        double mcov_lin = g0 * std::exp(-0.5 * a_lin) * rho_L / LamB_over_L;
        double mimp_lin = 0.5 * ap_lin * rho_L * u / (LA_over_L * LA_over_L * LamB_over_L);

        // Model B: a(zeta) = zeta^{1/3} (sub-critical non-entire power law)
        double a_13 = std::cbrt(zeta), ap_13 = (1.0 / 3.0) * std::pow(zeta, -2.0 / 3.0);
        double mcov_13 = g0 * std::exp(-0.5 * a_13) * rho_L / LamB_over_L;
        double mimp_13 = 0.5 * ap_13 * rho_L * u / (LA_over_L * LA_over_L * LamB_over_L);

        // Model C: a_p(zeta) = p * Ein(zeta), p = 2 (entire strictly increasing counterexample!)
        double p = 2.0;
        double a_ein = p * ein_real(zeta);
        double ap_ein = p * (-std::expm1(-zeta)) / zeta;
        double app_ein = p * ((1.0 + zeta) * std::exp(-zeta) - 1.0) / (zeta * zeta);
        double mcov_ein = g0 * std::exp(-0.5 * a_ein) * rho_L / LamB_over_L;
        double mimp_ein = 0.5 * ap_ein * rho_L * u / (LA_over_L * LA_over_L * LamB_over_L);
        double quart4_ein = std::pow(g0 * std::exp(-0.5 * a_ein) * rho_L, 4.0) / 4.0;
        // Exact Schrödinger potential V_eff / Lambda_B^2 = (a''/2 + a'^2/4 + a'/r) / Z_perp
        // Here rho' = -u, rho'' = +du/dr = -(du/dx)/RV_L. Since u + u^3 = x^{-2}, (1+3u^2) du/dx = -2 x^{-3}.
        double dudx = -2.0 / (x * x * x * (1.0 + 3.0 * u * u));
        double rho_p = -u;
        double rho_pp = -dudx / RV_L;
        double abar_p = ap_ein * rho_L * rho_p / (LA_over_L * LA_over_L);
        double abar_pp = (app_ein * (rho_L * rho_p / (LA_over_L * LA_over_L)) * (rho_L * rho_p / (LA_over_L * LA_over_L))) +
                         ap_ein * (rho_p * rho_p + rho_L * rho_pp) / (LA_over_L * LA_over_L);
        double Veff_over_LB2 = (0.5 * abar_pp + 0.25 * abar_p * abar_p + abar_p / r_L) / Z_perp;

        // Model D: polynomial gauge kinetic f_2(zeta) = (1 + zeta)^2 => a = 2 ln(1 + zeta)
        double a_poly = 2.0 * std::log(1.0 + zeta);
        double ap_poly = 2.0 / (1.0 + zeta);
        double mcov_poly = g0 * std::exp(-0.5 * a_poly) * rho_L / LamB_over_L;
        double mimp_poly = 0.5 * ap_poly * rho_L * u / (LA_over_L * LA_over_L * LamB_over_L);

        out << "    {\"x\": " << json_num(x)
            << ", \"u\": " << json_num(u)
            << ", \"rho_over_L\": " << json_num(rho_L)
            << ", \"cs_r2\": " << json_num(cs_r2)
            << ", \"mcov_bare\": " << json_num(g0 * rho_L)
            << ", \"mcov_lin\": " << json_num(mcov_lin)
            << ", \"mimp_lin\": " << json_num(mimp_lin)
            << ", \"mcov_pow13\": " << json_num(mcov_13)
            << ", \"mimp_pow13\": " << json_num(mimp_13)
            << ", \"mcov_ein2\": " << json_num(mcov_ein)
            << ", \"mimp_ein2\": " << json_num(mimp_ein)
            << ", \"quart4_ein2\": " << json_num(quart4_ein)
            << ", \"Veff_over_LB2_ein2\": " << json_num(Veff_over_LB2)
            << ", \"mcov_poly2\": " << json_num(mcov_poly)
            << ", \"mimp_poly2\": " << json_num(mimp_poly)
            << "}" << (i + 1 < x_grid.size() ? "," : "") << "\n";
    }
    out << "  ],\n";

    // Regular core patch with the EXACT source sign of arXiv:2611.30764v1 Eqs. (2.5) and (3.27):
    //   E > 0  =>  rho'(r) = +u(x) Lambda_*^2 > 0,  rho(x) = rho(0) + R_V Lambda_*^2 [c_0 - I(x)].
    // Assumed core boundary condition: rho(0) = 0 (arXiv:2611.30764v1 pp. 21-22), which gives
    // rho(inf) = c_0 R_V Lambda_*^2 >> v (NOT the EW vacuum BC rho(inf) = v).
    auto J_from_zero = [&](double x0) {
        // Cancel-free int_0^{x0} u(x) dx = c_0 - I(x0) = x0 * u0 + int_{u0}^inf (u+u^3)^{-1/2} du
        double u0 = solve_cubic_u(x0);
        double t0 = std::sqrt(u0);
        if (u0 > 1.0) {
            double s0 = 1.0 / t0;
            return x0 * u0 + 2.0 * gl_integrate([](double s) { return 1.0 / std::sqrt(1.0 + s * s * s * s); }, 0.0, s0, 32, 16);
        }
        return x0 * u0 + c0_exact - 2.0 * gl_integrate([](double t) { return 1.0 / std::sqrt(1.0 + t * t * t * t); }, 0.0, t0, 32, 16);
    };
    std::vector<double> x_grid_pos = {1e-10, 1e-8, 1e-5, 1e-3, 0.01, 0.1, 0.5, 1.0, 5.0};
    out << "  \"chameleon_profiles_correct_source_meta\": {\"source_sign\": \"exact_2611_E_gt_0_rhop_gt_0\", \"boundary_condition\": \"assumed_rho_0_eq_0_gives_rho_inf_gt_v\"},\n";
    out << "  \"chameleon_profiles_correct_source\": [\n";
    for (size_t i = 0; i < x_grid_pos.size(); ++i) {
        double x = x_grid_pos[i];
        double u = solve_cubic_u(x);
        double rho_L = RV_L * J_from_zero(x);
        double r_L = x * RV_L;
        double Z_perp = 1.0 + u * u;
        double LamB_over_L = std::sqrt(Z_perp);
        double zeta = (rho_L * rho_L) / (2.0 * LA_over_L * LA_over_L);
        double mimp_lin = 0.5 * rho_L * u / (LA_over_L * LA_over_L * LamB_over_L);
        double p = 2.0;
        double a_ein = p * ein_real(zeta);
        double ap_ein = (zeta > 1e-12) ? (p * (-std::expm1(-zeta)) / zeta) : p;
        double app_ein = (zeta > 1e-8) ? (p * ((1.0 + zeta) * std::exp(-zeta) - 1.0) / (zeta * zeta)) : (-p);
        double mcov_ein = g0 * std::exp(-0.5 * a_ein) * rho_L / LamB_over_L;
        double mimp_ein = 0.5 * ap_ein * rho_L * u / (LA_over_L * LA_over_L * LamB_over_L);
        double quart4_ein = std::pow(g0 * std::exp(-0.5 * a_ein) * rho_L, 4.0) / 4.0;
        double dudx = -2.0 / (x * x * x * (1.0 + 3.0 * u * u));
        double rho_p = +u;
        double rho_pp = dudx / RV_L;
        double abar_p = ap_ein * rho_L * rho_p / (LA_over_L * LA_over_L);
        double abar_pp = (app_ein * (rho_L * rho_p / (LA_over_L * LA_over_L)) * (rho_L * rho_p / (LA_over_L * LA_over_L))) +
                         ap_ein * (rho_p * rho_p + rho_L * rho_pp) / (LA_over_L * LA_over_L);
        double Veff_over_LB2 = (0.5 * abar_pp + 0.25 * abar_p * abar_p + abar_p / r_L) / Z_perp;
        out << "    {\"x\": " << json_num(x)
            << ", \"u\": " << json_num(u)
            << ", \"rho_over_L\": " << json_num(rho_L)
            << ", \"zeta\": " << json_num(zeta)
            << ", \"mimp_lin\": " << json_num(mimp_lin)
            << ", \"mcov_ein2\": " << json_num(mcov_ein)
            << ", \"mimp_ein2\": " << json_num(mimp_ein)
            << ", \"quart4_ein2\": " << json_num(quart4_ein)
            << ", \"Veff_over_LB2_ein2\": " << json_num(Veff_over_LB2)
            << "}" << (i + 1 < x_grid_pos.size() ? "," : "") << "\n";
    }
    out << "  ],\n";

    // Also integrate ODE for K(zeta, X) = X - f(zeta) X^2 with a = 0, positive-rho BC (rho' = -w < 0)
    // EOM: dG/dr = -(Lambda_*/Lambda_A)^2 * (1/4) f'(zeta) * rho * w^4 * r^2, where G = r^2 (w + f(zeta) w^3)
    // Integrate inward in s = ln(r / R_V) from s_max = ln(50) down to s_min = ln(1e-3).
    // Variables: y0 = G / R_V^2, y1 = rho / Lambda_*
    auto solve_k_ode = [&](const std::string& label, auto f_fn, auto fp_fn, auto fpp_fn, auto f3_fn, auto f4_fn,
                           double rho_inf_L, double RV_L_ode) {
        double s_max = std::log(50.0);
        double s_min = std::log(1.0e-3);
        int steps = 4000;
        double h = (s_min - s_max) / steps; // negative step (inward)
        double G_hat = 1.0; // asymptotic Coulomb tail r^2 w -> R_V^2
        double rho = rho_inf_L + RV_L_ode / 50.0;
        auto invert_w = [&](double x_val, double Gh, double rho_val) {
            double z = 0.5 * rho_val * rho_val;
            double f = f_fn(z);
            if (f <= 0.0) return Gh / (x_val * x_val);
            double rhs = Gh / (x_val * x_val * f);
            double q = rhs;
            double p = 1.0 / f;
            // Solve w^3 + p w = q via Cardano
            double disc = std::sqrt(0.25 * q * q + p * p * p / 27.0);
            double w = std::cbrt(0.5 * q + disc) - std::cbrt(disc - 0.5 * q);
            for (int it = 0; it < 4; ++it) {
                w -= (w * w * w + p * w - q) / (3.0 * w * w + p);
            }
            return w;
        };
        auto deriv = [&](double s_val, double Gh, double rho_val) {
            double x_val = std::exp(s_val);
            double w = invert_w(x_val, Gh, rho_val);
            double z = 0.5 * rho_val * rho_val;
            double fp = fp_fn(z);
            double dGh_ds = -0.25 * fp * rho_val * RV_L_ode * std::pow(w, 4.0) * std::pow(x_val, 3.0);
            double drho_ds = -RV_L_ode * w * x_val;
            return std::pair<double, double>{dGh_ds, drho_ds};
        };
        bool blew_up = false;
        double x_blow = 0.0;
        double x_last = std::exp(s_max), G_last = G_hat, rho_last = rho, w_last = invert_w(x_last, G_hat, rho);
        double max_ratio_mcov_LBperp = 0.0;
        double max_zeta = 0.5 * rho * rho;
        double max_MA_over_Lam_der4 = 0.0;
        for (int k = 0; k < steps; ++k) {
            double s = s_max + k * h;
            auto k1 = deriv(s, G_hat, rho);
            auto k2 = deriv(s + 0.5 * h, G_hat + 0.5 * h * k1.first, rho + 0.5 * h * k1.second);
            auto k3 = deriv(s + 0.5 * h, G_hat + 0.5 * h * k2.first, rho + 0.5 * h * k2.second);
            auto k4 = deriv(s + h, G_hat + h * k3.first, rho + h * k3.second);
            double Gn = G_hat + (h / 6.0) * (k1.first + 2.0 * k2.first + 2.0 * k3.first + k4.first);
            double rn = rho + (h / 6.0) * (k1.second + 2.0 * k2.second + 2.0 * k3.second + k4.second);
            if (!std::isfinite(Gn) || !std::isfinite(rn) || Gn > 1e12 || Gn <= 0.0 || rn <= 0.0 || rn > 1e12) {
                blew_up = true;
                x_blow = std::exp(s);
                break;
            }
            G_hat = Gn;
            rho = rn;
            x_last = std::exp(s + h);
            w_last = invert_w(x_last, G_hat, rho);
            G_last = G_hat;
            rho_last = rho;
            double z_cur = 0.5 * rho_last * rho_last;
            max_zeta = std::max(max_zeta, z_cur);
            max_ratio_mcov_LBperp = std::max(max_ratio_mcov_LBperp, g0 * rho_last);
            double f_cur = f_fn(z_cur);
            max_MA_over_Lam_der4 = std::max(max_MA_over_Lam_der4, std::pow(f_cur, 0.25) * g0 * rho_last);
        }
        // Compute full canonically normalized operator scales at x_last (Lambda_A = Lambda_*, delta_rho_Z = sqrt(K_X) delta_rho)
        double z_last = 0.5 * rho_last * rho_last;
        double f = f_fn(z_last), fp = fp_fn(z_last), fpp = fpp_fn(z_last), f3 = f3_fn(z_last), f4 = f4_fn(z_last);
        double KX = 1.0 + f * w_last * w_last;
        double Zr = 1.0 + 3.0 * f * w_last * w_last;
        double cs_r = std::sqrt(Zr / KX);
        double LB_perp = std::sqrt(KX);
        double MA_cov = std::sqrt(KX) * g0 * rho_last;
        double inf_val = std::numeric_limits<double>::infinity();
        double Lam_der4 = LB_perp / std::pow(f, 0.25);
        double Lam_der3 = std::pow(KX, 0.75) / std::sqrt(f * w_last);
        double Lam_mix8 = std::pow(2.0 * KX / (f * g0 * g0), 0.25);
        double Lam_mix7 = std::pow(std::pow(KX, 1.5) / (f * g0 * g0 * rho_last), 1.0 / 3.0);
        double Lam_mix6 = std::sqrt(2.0 * KX / (f * g0 * g0 * rho_last * rho_last));
        double Lam_4A8 = std::pow(4.0 * KX * KX / (f * std::pow(g0, 4.0)), 0.25);
        double lam_4A = 0.25 * f * std::pow(g0, 4.0) * std::pow(rho_last, 4.0);
        // Pure f0-piece and exact combined field-dependent operators from -f(zeta_bar + delta_zeta) (X_bar + delta_X)^2, X_bar = -w^2/2
        double Xbar2 = 0.25 * std::pow(w_last, 4.0);
        double c_fd_d5 = 0.5 * std::abs(fp) * rho_last * w_last * w_last / std::pow(KX, 1.5); // drZ (d drZ)^2
        double c_fd_rad_d5 = 1.5 * std::abs(fp) * rho_last * w_last * w_last / std::pow(KX, 1.5); // total drZ (d_r drZ)^2 incl. -1/2 from (d dr)^2
        double c_fd_d6 = 0.25 * std::abs(fp + fpp * rho_last * rho_last) * w_last * w_last / (KX * KX); // total drZ^2 (d drZ)^2
        double c_fd2_d6 = 0.25 * std::abs(fpp) * rho_last * rho_last * w_last * w_last / (KX * KX); // f'' piece of drZ^2 (d drZ)^2
        double c_fd_4A = 0.25 * std::abs(4.0 * f + fp * rho_last * rho_last) * std::pow(g0, 4.0) * std::pow(rho_last, 3.0) / std::sqrt(KX); // exact total drZ A^4
        double c_fd_A2dr_d5 = std::abs(2.0 * f + fp * rho_last * rho_last) * g0 * g0 * rho_last * w_last / KX; // exact total drZ (d_r drZ) A^2
        double c_mix7_tot = std::abs(f + 0.5 * fp * rho_last * rho_last) * g0 * g0 * rho_last / std::pow(KX, 1.5); // exact total drZ (d drZ)^2 A^2
        double Lam_fd_d5 = (c_fd_d5 > 0.0) ? 1.0 / c_fd_d5 : inf_val;
        double Lam_fd_rad_d5 = (c_fd_rad_d5 > 0.0) ? 1.0 / c_fd_rad_d5 : inf_val;
        double Lam_fd_d6 = (c_fd_d6 > 0.0) ? 1.0 / std::sqrt(c_fd_d6) : inf_val;
        double Lam_fd2_d6 = (c_fd2_d6 > 0.0) ? 1.0 / std::sqrt(c_fd2_d6) : inf_val;
        double Lam_fd_4A = (c_fd_4A > 0.0) ? 1.0 / c_fd_4A : inf_val;
        double Lam_fd_A2dr_d5 = (c_fd_A2dr_d5 > 0.0) ? 1.0 / c_fd_A2dr_d5 : inf_val;
        double Lam_mix7_tot = (c_mix7_tot > 0.0) ? std::pow(1.0 / c_mix7_tot, 1.0 / 3.0) : inf_val;
        // Effective scalar mass-squared (without IBP of kinetic-mass mixing): L = -1/2 m^2 drZ^2
        double m2_rho_eff = (fp + fpp * rho_last * rho_last) * Xbar2 / KX;
        double c_fd_dA2 = std::abs(g0 * g0 * rho_last * KX + 0.5 * fp * g0 * g0 * std::pow(rho_last, 3.0) * w_last * w_last) / std::sqrt(KX);
        double lam_fd_dr2A2 = 0.25 * std::abs(fp) * g0 * g0 * rho_last * rho_last * w_last * w_last / KX;
        double lam_fd2_dr2A2 = 0.25 * std::abs(fpp) * g0 * g0 * std::pow(rho_last, 4.0) * w_last * w_last / KX;
        double d4f_drho4 = 3.0 * fpp + 6.0 * f3 * rho_last * rho_last + f4 * std::pow(rho_last, 4.0);
        double lam_fd_dr4 = std::abs(d4f_drho4) * Xbar2 / (24.0 * KX * KX);
        double Lam_EFT_norm = std::min({Lam_der4, Lam_der3, Lam_mix8, Lam_mix7, Lam_mix7_tot, Lam_mix6, Lam_4A8,
                                        Lam_fd_d5, Lam_fd_rad_d5, Lam_fd_d6, Lam_fd2_d6, Lam_fd_4A, Lam_fd_A2dr_d5});
        auto json_opt = [](double v) { return std::isfinite(v) ? json_num(v) : std::string("null"); };
        return std::string("    {\"model\": \"") + label + "\", \"blew_up\": " + (blew_up ? "true" : "false") +
               ", \"x_stop\": " + json_num(blew_up ? x_blow : x_last) +
               ", \"G_hat_last\": " + json_num(G_last) +
               ", \"rho_over_L_last\": " + json_num(rho_last) +
               ", \"max_zeta\": " + json_num(max_zeta) +
               ", \"w_last\": " + json_num(w_last) +
               ", \"KX_last\": " + json_num(KX) +
               ", \"Zr_last\": " + json_num(Zr) +
               ", \"cs_r_last\": " + json_num(cs_r) +
               ", \"LB_perp_last\": " + json_num(LB_perp) +
               ", \"MA_cov_last\": " + json_num(MA_cov) +
               ", \"max_mcov_over_LB_perp\": " + json_num(max_ratio_mcov_LBperp) +
               ", \"Lam_der4_last\": " + json_num(Lam_der4) +
               ", \"Lam_der3_last\": " + json_num(Lam_der3) +
               ", \"Lam_mix6_last\": " + json_num(Lam_mix6) +
               ", \"Lam_mix7_last\": " + json_num(Lam_mix7) +
               ", \"Lam_mix8_last\": " + json_num(Lam_mix8) +
               ", \"Lam_4A8_last\": " + json_num(Lam_4A8) +
               ", \"Lam_fd_d5_last\": " + json_opt(Lam_fd_d5) +
               ", \"Lam_fd_rad_d5_last\": " + json_opt(Lam_fd_rad_d5) +
               ", \"Lam_fd_d6_last\": " + json_opt(Lam_fd_d6) +
               ", \"Lam_fd2_d6_last\": " + json_opt(Lam_fd2_d6) +
               ", \"Lam_fd_4A_last\": " + json_opt(Lam_fd_4A) +
               ", \"Lam_fd_A2dr_d5_last\": " + json_opt(Lam_fd_A2dr_d5) +
               ", \"Lam_EFT_norm_last\": " + json_num(Lam_EFT_norm) +
               ", \"MA_cov_over_Lam_der4_last\": " + json_num(MA_cov / Lam_der4) +
               ", \"max_MA_cov_over_Lam_der4\": " + json_num(max_MA_over_Lam_der4) +
               ", \"MA_cov_over_Lam_EFT_norm_last\": " + json_num(MA_cov / Lam_EFT_norm) +
               ", \"lam_4A_last\": " + json_num(lam_4A) +
               ", \"lam_fd_dr2A2_last\": " + json_num(lam_fd_dr2A2) +
               ", \"lam_fd2_dr2A2_last\": " + json_num(lam_fd2_dr2A2) +
               ", \"lam_fd_dr4_last\": " + json_num(lam_fd_dr4) +
               ", \"c_fd_dA2_last\": " + json_num(c_fd_dA2) +
               ", \"m2_rho_eff_last\": " + json_num(m2_rho_eff) + "}";
    };

    out << "  \"k_chameleon_ode\": [\n";
    out << solve_k_ode("f_const_1",
                       [](double) { return 1.0; },
                       [](double) { return 0.0; },
                       [](double) { return 0.0; },
                       [](double) { return 0.0; },
                       [](double) { return 0.0; }, 0.25, 10.0) << ",\n";
    out << solve_k_ode("f_1_plus_zeta",
                       [](double z) { return 1.0 + z; },
                       [](double) { return 1.0; },
                       [](double) { return 0.0; },
                       [](double) { return 0.0; },
                       [](double) { return 0.0; }, 0.25, 10.0) << ",\n";
    out << solve_k_ode("f_1_plus_zeta_sq",
                       [](double z) { return (1.0 + z) * (1.0 + z); },
                       [](double z) { return 2.0 * (1.0 + z); },
                       [](double) { return 2.0; },
                       [](double) { return 0.0; },
                       [](double) { return 0.0; }, 0.25, 10.0) << ",\n";
    out << solve_k_ode("f_exp_zeta_small",
                       [](double z) { return std::exp(std::min(z, 200.0)); },
                       [](double z) { return std::exp(std::min(z, 200.0)); },
                       [](double z) { return std::exp(std::min(z, 200.0)); },
                       [](double z) { return std::exp(std::min(z, 200.0)); },
                       [](double z) { return std::exp(std::min(z, 200.0)); }, 0.25, 10.0) << ",\n";
    out << solve_k_ode("f_decreasing_inv",
                       [](double z) { return 1.0 / (1.0 + z); },
                       [](double z) { return -1.0 / ((1.0 + z) * (1.0 + z)); },
                       [](double z) { return 2.0 / std::pow(1.0 + z, 3.0); },
                       [](double z) { return -6.0 / std::pow(1.0 + z, 4.0); },
                       [](double z) { return 24.0 / std::pow(1.0 + z, 5.0); }, 0.25, 10.0) << "\n";
    out << "  ]\n";
    out << "}\n";
}

// ============================================================================
// Module 4: WGC + Barbieri-Giudice sensitivity scan & constrained optima
// ============================================================================

void write_wgc_bg(const std::string& path) {
    std::ofstream out(path);
    out << "{\n";

    // B-L electric WGC (m_nu <= g_{B-L} M_Pl <=> g_{B-L} >= m_nu / M_Pl for unit-charge Dirac nu,
    // dropping the O(1) sqrt(2) factor) and conditional magnetic WGC estimate (assuming unbroken long-range U(1)_{B-L}).
    double m_nu_005 = 0.05e-9; // GeV
    double m_nu_010 = 0.10e-9; // GeV
    double g_BL_max = 1.0e-24;
    out << "  \"u1_BL_bounds\": {\n";
    out << "    \"g_min_mNu_0p05eV_Mred\": " << json_num(m_nu_005 / M_PL_RED) << ",\n";
    out << "    \"g_min_mNu_0p10eV_Mred\": " << json_num(m_nu_010 / M_PL_RED) << ",\n";
    out << "    \"g_min_mNu_0p10eV_Mfull\": " << json_num(m_nu_010 / M_PL_FULL) << ",\n";
    out << "    \"g_max_EotWash\": " << json_num(g_BL_max) << ",\n";
    out << "    \"Lambda_mag_max_Mred_GeV\": " << json_num(g_BL_max * M_PL_RED) << ",\n";
    out << "    \"Lambda_mag_max_Mfull_GeV\": " << json_num(g_BL_max * M_PL_FULL) << ",\n";
    out << "    \"g_MPl_at_mNu_0p10eV_GeV\": " << json_num(m_nu_010) << "\n";
    out << "  },\n";

    // Fermionic model constrained optimization across c_loop = (y^2 / 4pi^2) * log(Lambda_EFT / m_L)
    std::vector<double> c_loops = {1e-6, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.15, 0.25, 0.5};
    out << "  \"fermionic_constrained_opt\": [\n";
    for (size_t i = 0; i < c_loops.size(); ++i) {
        double c = c_loops[i];
        // Analytic optimum on xi / eta = c, 0 < xi < 1, eta > 1 => c < xi < 1:
        // d/dxi [ 2 + xi/(1-xi) - xi/(c+xi) ] = 1/(1-xi)^2 - c/(c+xi)^2 = 0
        // => xi_* = sqrt(c) * (1 - sqrt(c)) / (1 + sqrt(c))
        double sc = std::sqrt(c);
        double xi_star = sc * (1.0 - sc) / (1.0 + sc);
        bool interior = (xi_star > c && xi_star < 1.0);
        double xi_opt = interior ? xi_star : c;
        double eta_opt = xi_opt / c;
        double d_mN = xi_opt / (1.0 - xi_opt);
        double d_mL = eta_opt / (1.0 + eta_opt);
        double d_mc1 = 2.0 + d_mN - d_mL;
        double yv_over_mc1 = std::sqrt(2.0 * (1.0 - xi_opt) * (1.0 + eta_opt));

        // Numerical grid check on xi in [c + 1e-9, 1 - 1e-9]
        double best_grid = 1e30, xi_grid = xi_opt;
        for (int k = 0; k <= 20000; ++k) {
            double t = static_cast<double>(k) / 20000.0;
            double xi = c + (1.0 - c) * (0.0001 + 0.9998 * t);
            double eta = xi / c;
            double val = 2.0 + xi / (1.0 - xi) - eta / (1.0 + eta);
            if (val < best_grid) {
                best_grid = val;
                xi_grid = xi;
            }
        }
        // Check exact identity Delta_mc1 >= 4 mc1^2 / (y^2 v^2)
        double quad_rhs = 4.0 / (yv_over_mc1 * yv_over_mc1);
        out << "    {\"c_loop\": " << json_num(c)
            << ", \"interior\": " << (interior ? "true" : "false")
            << ", \"xi_opt\": " << json_num(xi_opt)
            << ", \"eta_opt\": " << json_num(eta_opt)
            << ", \"Delta_mN\": " << json_num(d_mN)
            << ", \"Delta_mL\": " << json_num(d_mL)
            << ", \"Delta_mc1\": " << json_num(d_mc1)
            << ", \"Delta_mc1_grid\": " << json_num(best_grid)
            << ", \"xi_grid\": " << json_num(xi_grid)
            << ", \"yv_over_mc1\": " << json_num(yv_over_mc1)
            << ", \"quad_lb_4_mc1_over_yv_sq\": " << json_num(quad_rhs)
            << "}" << (i + 1 < c_loops.size() ? "," : "") << "\n";
    }
    out << "  ],\n";

    // Magnetic-scale vs fine-tuning trade-off for y = 1, 2, sqrt(4*pi) at Lambda_mag = m_chi1 = g * M_Pl
    std::vector<double> mchi_over_v = {0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 50.0};
    out << "  \"magnetic_tuning_tradeoff\": [\n";
    bool first = true;
    for (double yv_choice : {1.0, 2.0, std::sqrt(4.0 * PI)}) {
        for (double r : mchi_over_v) {
            // Fixed r = m_chi1 / v, with y = yv_choice => 2 (1-xi)(1+eta) = y^2 / r^2
            // Minimize Delta_mc1 subject to eta > 1, 0 < xi < 1, (1-xi)(1+eta) = K := y^2/(2 r^2)
            // Substitute 1+eta = K/(1-xi), eta = K/(1-xi) - 1 > 1 => 1-xi < K/2.
            // Delta_mc1 = 2 + xi/(1-xi) - (1 - (1-xi)/K) = 1 + 1/(1-xi) - 1 + (1-xi)/K = (1-xi)^{-1} + (1-xi)/K!
            // AM-GM minimum at 1-xi = sqrt(K) (valid if sqrt(K) < K/2 <=> K > 4, and sqrt(K) < 1 <=> K < 1)
            // Wait: if K >= 1, 1-xi is constrained by (0, 1) and < K/2, so minimum is as 1-xi -> 1^- (xi -> 0^+), giving 1 + 1/K!
            // If K < 1, 1-xi < K/2 < sqrt(K), so minimum is at 1-xi = K/2 (eta = 1), giving 2/K + 1/2!
            double K = (yv_choice * yv_choice) / (2.0 * r * r);
            double d_min_exact = (K >= 2.0) ? (1.0 + 1.0 / K) : (2.0 / K + 0.5);
            // Also check lower bound 4 r^2 / y^2 = 2 / K
            double d_quad_lb = 2.0 / K;
            if (!first) out << ",\n";
            first = false;
            out << "    {\"y\": " << json_num(yv_choice)
                << ", \"mchi1_over_v\": " << json_num(r)
                << ", \"K\": " << json_num(K)
                << ", \"Delta_mc1_inf\": " << json_num(d_min_exact)
                << ", \"Delta_quad_lb\": " << json_num(d_quad_lb)
                << "}";
        }
    }
    out << "\n  ]\n";
    out << "}\n";
}

} // namespace

int main(int argc, char** argv) {
    std::string out_dir = (argc >= 2) ? argv[1] : "data";
    std::filesystem::create_directories(out_dir);
    write_add_ckn(out_dir + "/slurm_add_ckn.json");
    write_threshold_dos(out_dir + "/slurm_threshold_dos.json");
    write_classicalizer(out_dir + "/slurm_classicalizer.json");
    write_wgc_bg(out_dir + "/slurm_wgc_bg.json");
    std::cout << "Wrote 4 deterministic JSON datasets to " << out_dir << "\n";
    return 0;
}
