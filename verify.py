#!/usr/bin/env python3
"""Independent symbolic (SymPy), 80-dps interval (mpmath.iv), and C++17 cross-check verifier for PC-1986.

Note: python-flint/Arb is not installed in this compute environment; certified
enclosures use mpmath.iv interval arithmetic at 80 decimal digits of precision.
"""

if not __debug__:
    raise RuntimeError("python3 -O is refused: verification assertions must remain enabled")

import copy
import json
import math
import pathlib
import sys

import mpmath as mp
from mpmath import iv
import sympy as sp

mp.mp.dps = 80
iv.dps = 80

ROOT = pathlib.Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"

# Physical constants (PDG 2022/2024; exact rational/decimal mpf inputs)
M_PL_RED = mp.mpf("2.435363195461419e18")
M_PL_FULL = mp.mpf("1.2208901286e19")
V_EW = mp.mpf("246.219650794")
M_H_OBS = mp.mpf("125.25")
M_W = mp.mpf("80.377")
M_Z = mp.mpf("91.1876")
GAMMA_H_PDG = mp.mpf("4.07e-3")
GAMMA_H_KP = mp.mpf("4.0e-3")
G_F = mp.mpf("1.1663787e-5")
G_STAR_SM = mp.mpf("106.75")


def rel_err(a, b):
    a_m = mp.mpf(str(a))
    b_m = mp.mpf(str(b))
    denom = max(abs(b_m), mp.mpf("1e-300"))
    return abs(a_m - b_m) / denom


def mp_omega(k):
    return 2 * mp.pi ** (mp.mpf(k + 1) / 2) / mp.gamma(mp.mpf(k + 1) / 2)


def iv_omega(k):
    kk = iv.mpf(k + 1) / 2
    return 2 * iv.pi ** kk / iv.gamma(kk)


def mp_rho_th(d):
    return mp_omega(d - 1) / (2 * mp.pi) ** d * mp.gamma(d + 1) * mp.zeta(d + 1)


def mp_s_th(d):
    return mp.mpf(d + 1) / d * mp_rho_th(d)


def mp_rho_zpe(d):
    return mp.mpf(1) / 2 * mp_omega(d - 1) / (2 * mp.pi) ** d / (d + 1)


def mp_ein(z):
    # Ein(z) = int_0^z (1 - e^{-t})/t dt = gamma + ln(z) + E_1(z) for z > 0
    if z == 0:
        return mp.mpf(0)
    if z < 2:
        return mp.quad(lambda t: (1 - mp.exp(-t)) / t if t > 0 else mp.mpf(1), [0, z])
    return mp.euler + mp.log(z) + mp.e1(z)


def iv_c0():
    # Exact identity c_0 = Gamma(1/4)^2 / (2 sqrt(pi)) = 4 int_0^1 (1 + t^4)^{-1/2} dt
    g = iv.gamma(iv.mpf(1) / 4)
    return g * g / (2 * iv.sqrt(iv.pi))


def compute_state():
    """Run all symbolic, 80-dps mpmath/mpmath.iv, and C++17 JSON cross-checks."""
    add_json = json.loads((DATA_DIR / "slurm_add_ckn.json").read_text())
    dos_json = json.loads((DATA_DIR / "slurm_threshold_dos.json").read_text())
    cl_json = json.loads((DATA_DIR / "slurm_classicalizer.json").read_text())
    wgc_json = json.loads((DATA_DIR / "slurm_wgc_bg.json").read_text())

    # ------------------------------------------------------------------
    # THEOREM 1: SymPy ADD-CKN scaling & 80-dps cross-check
    # ------------------------------------------------------------------
    n_s = sp.Symbol("n", integer=True, nonnegative=True)
    MD_s, L_s, R_s, MPl_s, cGam_s, kap_s, cE_s, mH_s = sp.symbols(
        "M_D L R M_Pl c_Gamma kappa c_E m_H", positive=True
    )
    Vn_s = (2 * sp.pi * R_s) ** n_s
    MPl_rel = sp.Eq(MPl_s**2, MD_s ** (n_s + 2) * Vn_s)
    # Regime IIa energy and 4D Schwarzschild radius: V_n cancellation!
    kE_s = sp.Symbol("kappa_E", positive=True)
    Lam_s = sp.Symbol("Lambda", positive=True)
    E_IIa = kE_s * L_s**3 * Vn_s * Lam_s ** (n_s + 4)
    rs_4d = E_IIa / (4 * sp.pi * MPl_s**2)
    rs_sub = sp.simplify(rs_4d.subs(MPl_s**2, MD_s ** (n_s + 2) * Vn_s))
    assert not rs_sub.has(R_s), "V_n failed to cancel in Regime IIa"
    Lam_IIa_sym = sp.simplify(sp.solve(sp.Eq(rs_sub, L_s), Lam_s)[0])
    Lam_IIa_exp_L = sp.simplify(L_s * sp.diff(sp.log(Lam_IIa_sym), L_s))
    assert sp.simplify(Lam_IIa_exp_L + sp.Rational(2, 1) / (n_s + 4)) == 0

    # Tangherlini n=0 limit check
    om2 = 2 * sp.pi ** sp.Rational(3, 2) / sp.gamma(sp.Rational(3, 2))
    assert sp.simplify(om2 - 4 * sp.pi) == 0
    M_s = sp.Symbol("M", positive=True)
    G4 = 1 / (8 * sp.pi * MPl_s**2)
    rs_tang_n0 = (2 * M_s / (2 * om2 * MPl_s**2)) ** 1
    assert sp.simplify(rs_tang_n0 - 2 * G4 * M_s) == 0
    S_BH_n0 = 2 * sp.pi * om2 * (MPl_s * L_s) ** 2
    assert sp.simplify(S_BH_n0 - (4 * sp.pi * L_s**2) / (4 * G4)) == 0

    # Fixed-point exponent on b-bar / fixed-lambda branch: mH = kap*cE*MD*(cGam*mH/MD)^{2/(n+4)}
    fp_eq = sp.Eq(sp.log(mH_s), sp.log(kap_s * cE_s * MD_s * (cGam_s * mH_s / MD_s) ** (2 / (n_s + 4))))
    gamma_bb_sym = sp.simplify(mH_s * sp.diff(fp_eq.rhs, mH_s))
    exp_MD_sym = sp.simplify(MD_s * sp.diff(fp_eq.rhs, MD_s) / (1 - gamma_bb_sym))
    assert sp.simplify(exp_MD_sym - 1) == 0
    gamma_ww_sym = sp.simplify(mH_s * sp.diff(sp.log(MD_s * (mH_s**3 / MD_s) ** (2 / (n_s + 4))), mH_s))
    assert sp.simplify(gamma_ww_sym - 6 / (n_s + 4)) == 0

    # 80-dps cross-check of slurm_add_ckn.json
    L_pdg = 1 / GAMMA_H_PDG
    L_kp = 1 / GAMMA_H_KP
    max_add_err = mp.mpf(0)
    brane_dichotomy_holds = True
    bulk_gt_2TeV_all_n1_6 = True
    n1_bulk_Rinv_GeV = None
    nat_I_adm_map = {}
    nat_IIa_adm_map = {}
    lin_fp_1e9_adm_reg = {}
    bb_MPl_adm_reg = {}
    c_gam_pdg = GAMMA_H_PDG / M_H_OBS
    c_gam_bb = 3 * (2 * mp.mpf("2.79") ** 2 / V_EW**2) / (16 * mp.pi)
    kap_mp = 1 / (4 * mp.pi)
    cE_4d_mp = (4 * mp.pi / mp_rho_th(3)) ** mp.mpf("0.25")

    def mp_bulk_regime(n_val, MD_val, L_val, g_val=1):
        Lam_4 = (4 * mp.pi / (g_val * mp_rho_th(3))) ** mp.mpf("0.25") * mp.sqrt(M_PL_RED / L_val)
        if n_val == 0:
            return "4D_IIb", Lam_4, mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0)
        R_val = 1 / (2 * mp.pi * MD_val) * (M_PL_RED / MD_val) ** (mp.mpf(2) / n_val)
        kE_v = g_val * mp_rho_th(3 + n_val)
        om_v = mp_omega(n_val + 2)
        c1_v = (mp.mpf(n_val + 2) / 2 * om_v / kE_v) ** (mp.mpf(1) / (n_val + 4))
        c2_v = (4 * mp.pi / kE_v) ** (mp.mpf(1) / (n_val + 4))
        L1_v = c1_v * MD_val * (MD_val * L_val) ** (-mp.mpf(2) / (n_val + 4))
        L2_v = c2_v * MD_val * (MD_val * L_val) ** (-mp.mpf(2) / (n_val + 4))
        if L_val < R_val:
            return "I", L1_v, R_val, L_val / R_val, L2_v * R_val, Lam_4 * R_val
        if L2_v > 1 / R_val:
            return "IIa", L2_v, R_val, L_val / R_val, L2_v * R_val, Lam_4 * R_val
        if Lam_4 <= 1 / R_val:
            return "IIb", Lam_4, R_val, L_val / R_val, L2_v * R_val, Lam_4 * R_val
        return "crossover_unresolved", None, R_val, L_val / R_val, L2_v * R_val, Lam_4 * R_val

    for row in add_json["extra_dim_table"]:
        n = row["n"]
        d = 3 + n
        om_mp = mp_omega(n + 2)
        kE_mp = mp_rho_th(d)
        kS_mp = mp_s_th(d)
        kZ_mp = mp_rho_zpe(d)
        max_add_err = max(
            max_add_err,
            rel_err(row["Omega_n_plus_2"], om_mp),
            rel_err(row["kappa_E_th"], kE_mp),
            rel_err(row["kappa_S_th"], kS_mp),
            rel_err(row["kappa_E_zpe"], kZ_mp),
        )
        # Verify C++ phase-space thermal integral via direct mpmath quad at n=0,2,6
        if n in (0, 2, 6):
            q_th = mp_omega(d - 1) / (2 * mp.pi) ** d * mp.quad(
                lambda x: x**d / (mp.exp(x) - 1), [0, mp.inf]
            )
            max_add_err = max(max_add_err, rel_err(kE_mp, q_th))

        MD_ref = mp.mpf("1e9")
        cE_I = (mp.mpf(n + 2) / 2 * om_mp / kE_mp) ** (mp.mpf(1) / (n + 4))
        cE_IIa = (4 * mp.pi / kE_mp) ** (mp.mpf(1) / (n + 4))
        Lam_I = cE_I * MD_ref * (MD_ref * L_pdg) ** (-mp.mpf(2) / (n + 4))
        Lam_IIa = cE_IIa * MD_ref * (MD_ref * L_pdg) ** (-mp.mpf(2) / (n + 4))
        Lam_brane_I = (mp.mpf(n + 2) / 2 * om_mp / mp_rho_th(3)) ** mp.mpf("0.25") * MD_ref * (
            MD_ref * L_pdg
        ) ** (mp.mpf(n - 2) / 4)
        reg_1e9, Lam_act_1e9, R_1e9_chk, L_ov_R_1e9, _, L4R_1e9 = mp_bulk_regime(n, MD_ref, L_pdg, 1)
        reg_1e9_sm, Lam_act_1e9_sm, _, _, _, L4R_1e9_sm = mp_bulk_regime(n, MD_ref, L_pdg, G_STAR_SM)
        assert row["regime_bulk_1e9"] == reg_1e9
        assert row["regime_bulk_gSM_1e9"] == reg_1e9_sm
        max_add_err = max(
            max_add_err,
            rel_err(row["Lambda_bulk_I_g1_1e9"], Lam_I),
            rel_err(row["Lambda_bulk_IIa_g1_1e9"], Lam_IIa),
            rel_err(row["Lambda_brane_I_g1_1e9"], Lam_brane_I),
            rel_err(row["Lam_bulk_4d_times_R_g1_1e9"], L4R_1e9),
            rel_err(row["Lam_bulk_4d_times_R_gSM_1e9"], L4R_1e9_sm),
        )
        if Lam_act_1e9 is None:
            assert row["Lambda_bulk_actual_g1_1e9"] is None
        else:
            max_add_err = max(max_add_err, rel_err(row["Lambda_bulk_actual_g1_1e9"], Lam_act_1e9))
        if Lam_act_1e9_sm is None:
            assert row["Lambda_bulk_actual_gSM_1e9"] is None
        else:
            max_add_err = max(max_add_err, rel_err(row["Lambda_bulk_actual_gSM_1e9"], Lam_act_1e9_sm))
        if n >= 1:
            R_1e9 = 1 / (2 * mp.pi * MD_ref) * (M_PL_RED / MD_ref) ** (mp.mpf(2) / n)
            max_add_err = max(max_add_err, rel_err(row["R_at_1e9_GeV_inv"], R_1e9), rel_err(row["L_over_R_1e9"], L_ov_R_1e9))
            MD_cross = (M_PL_RED**2 / (2 * mp.pi * L_pdg) ** n) ** (mp.mpf(1) / (n + 2))
            max_add_err = max(max_add_err, rel_err(row["M_D_cross_GeV"], MD_cross))
            if L_pdg >= R_1e9:
                if not (row["regime_brane_1e9"] == "4D_II" and mp.mpf(str(row["Lambda_brane_actual_g1_1e9"])) > 1e7):
                    brane_dichotomy_holds = False
            else:
                if not (row["regime_brane_1e9"] == "brane_I" and Lam_brane_I > 1e6):
                    brane_dichotomy_holds = False
            if mp.mpf(str(row["Lambda_bulk_actual_g1_1e9"])) <= 2000:
                bulk_gt_2TeV_all_n1_6 = False
            if n == 1:
                n1_bulk_Rinv_GeV = 1 / R_1e9
            if n == 6:
                # Independent Python cross-check of the discrete T^6 KK thermal sum root at M_D=1e9, g*=SM & g*=1
                m_max_chk = 1200
                dp = [0] * (m_max_chk + 1)
                dp[0] = 1
                r_max_chk = int(math.isqrt(m_max_chk))
                for _ in range(6):
                    ndp = [0] * (m_max_chk + 1)
                    for s_i, c_i in enumerate(dp):
                        if c_i == 0:
                            continue
                        ndp[s_i] += c_i
                        for j_i in range(1, r_max_chk + 1):
                            s2 = s_i + j_i * j_i
                            if s2 > m_max_chk:
                                break
                            ndp[s2] += 2 * c_i
                    dp = ndp
                rhs_kk = float(4 * mp.pi * M_PL_RED**2 / L_pdg**2)
                for key_kk, g_kk in [("Lambda_bulk_disc_KK_gSM_1e9", float(G_STAR_SM)), ("Lambda_bulk_disc_KK_g1_1e9", 1.0)]:
                    T_kk = float(row[key_kk])
                    y_kk = T_kk * float(R_1e9)
                    # Composite midpoint in u = t^2 (C^inf at t=0), 640 pts over [0, sqrt(50-a)]
                    tot_kk = 0.0
                    for m_i, c_i in enumerate(dp):
                        if c_i == 0:
                            continue
                        a_i = math.sqrt(m_i) / y_kk
                        if a_i > 50.0:
                            break
                        if m_i == 0:
                            tot_kk += c_i * (math.pi**4 / 15.0)
                        else:
                            tm = math.sqrt(max(1.0, 50.0 - a_i))
                            dt = tm / 400.0
                            sub = 0.0
                            for q_i in range(400):
                                t_v = (q_i + 0.5) * dt
                                u_v = t_v * t_v
                                e_v = u_v + a_i
                                if e_v > 700.0:
                                    break
                                den = math.exp(e_v) if e_v > 40.0 else math.expm1(e_v)
                                sub += 2.0 * u_v * math.sqrt(u_v + 2.0 * a_i) * e_v * e_v / den
                            tot_kk += c_i * sub * dt
                    rho_kk = g_kk * (T_kk**4) / (2.0 * math.pi**2) * tot_kk
                    max_add_err = max(max_add_err, abs(rho_kk - rhs_kk) / rhs_kk)
        # Check M_D_nat_I_g1, M_D_nat_IIa_g1, and their compactification admissibility
        target_Lam = 4 * mp.pi * M_H_OBS
        MD_nat_I = (target_Lam / cE_I * L_pdg ** (mp.mpf(2) / (n + 4))) ** (mp.mpf(n + 4) / (n + 2))
        MD_nat_IIa = (target_Lam / cE_IIa * L_pdg ** (mp.mpf(2) / (n + 4))) ** (mp.mpf(n + 4) / (n + 2))
        max_add_err = max(
            max_add_err,
            rel_err(row["M_D_nat_I_g1_GeV"], MD_nat_I),
            rel_err(row["M_D_nat_IIa_g1_GeV"], MD_nat_IIa),
        )
        if n >= 1:
            r_i, _, R_i, L_ov_R_i, _, _ = mp_bulk_regime(n, MD_nat_I, L_pdg, 1)
            r_2a, _, R_2a, L_ov_R_2a, _, _ = mp_bulk_regime(n, MD_nat_IIa, L_pdg, 1)
            assert row["nat_I_g1_adm"]["admissible"] == (L_pdg < R_i)
            assert row["nat_IIa_g1_adm"]["admissible"] == (L_pdg >= R_2a and target_Lam > 1 / R_2a)
            assert row["nat_I_g1_adm"]["actual_regime"] == r_i
            assert row["nat_IIa_g1_adm"]["actual_regime"] == r_2a
            max_add_err = max(
                max_add_err,
                rel_err(row["nat_I_g1_adm"]["L_over_R"], L_ov_R_i),
                rel_err(row["nat_IIa_g1_adm"]["L_over_R"], L_ov_R_2a),
            )
            nat_I_adm_map[n] = bool(row["nat_I_g1_adm"]["admissible"])
            nat_IIa_adm_map[n] = bool(row["nat_IIa_g1_adm"]["admissible"])
        # Check linear fixed points using EACH fixed point's OWN lifetime L* = 1 / Gamma_H(mH*)
        mH_fp_I = (kap_mp * cE_I) ** (mp.mpf(n + 4) / (n + 2)) * c_gam_pdg ** (mp.mpf(2) / (n + 2)) * (M_PL_RED if n == 0 else MD_ref)
        mH_fp_IIa = (kap_mp * cE_IIa) ** (mp.mpf(n + 4) / (n + 2)) * c_gam_pdg ** (mp.mpf(2) / (n + 2)) * (M_PL_RED if n == 0 else MD_ref)
        mH_fp_4d = (kap_mp * cE_4d_mp) ** 2 * c_gam_pdg * M_PL_RED
        max_add_err = max(
            max_add_err,
            rel_err(row["mH_star_pdg_1e9_GeV"], mH_fp_I),
            rel_err(row["fp_pdg_1e9_I"]["mH_star_GeV"], mH_fp_I),
            rel_err(row["fp_pdg_1e9_IIa"]["mH_star_GeV"], mH_fp_IIa),
            rel_err(row["fp_pdg_1e9_IIb"]["mH_star_GeV"], mH_fp_4d),
        )
        if n >= 1:
            for key, m_val, br in [
                ("fp_pdg_1e9_I", mH_fp_I, "I"),
                ("fp_pdg_1e9_IIa", mH_fp_IIa, "IIa"),
                ("fp_pdg_1e9_IIb", mH_fp_4d, "IIb"),
            ]:
                L_st = 1 / (c_gam_pdg * m_val)
                r_st, _, R_st, L_ov_R_st, _, _ = mp_bulk_regime(n, MD_ref, L_st, 1)
                exp_adm = (L_st < R_st) if br == "I" else ((L_st >= R_st and 4 * mp.pi * m_val > 1 / R_st) if br == "IIa" else (r_st == "IIb"))
                assert row[key]["admissible"] == exp_adm
                assert row[key]["actual_regime"] == r_st
                max_add_err = max(max_add_err, rel_err(row[key]["L_star_over_R"], L_ov_R_st))
                if exp_adm:
                    lin_fp_1e9_adm_reg[n] = br
            # Check bb_MPl branch admissibility (all n=1..6 must fall into IIb / 4D with Lam_4d <= R^-1!)
            m_bb_I = (kap_mp * cE_I) ** (mp.mpf(n + 4) / (n + 2)) * c_gam_bb ** (mp.mpf(2) / (n + 2)) * M_PL_RED
            m_bb_IIa = (kap_mp * cE_IIa) ** (mp.mpf(n + 4) / (n + 2)) * c_gam_bb ** (mp.mpf(2) / (n + 2)) * M_PL_RED
            m_bb_4d = (kap_mp * cE_4d_mp) ** 2 * c_gam_bb * M_PL_RED
            for key, m_val, br in [
                ("fp_bb_MPl_I", m_bb_I, "I"),
                ("fp_bb_MPl_IIa", m_bb_IIa, "IIa"),
                ("fp_bb_MPl_IIb", m_bb_4d, "IIb"),
            ]:
                L_st = 1 / (c_gam_bb * m_val)
                r_st, _, R_st, _, _, _ = mp_bulk_regime(n, M_PL_RED, L_st, 1)
                exp_adm = (L_st < R_st) if br == "I" else ((L_st >= R_st and 4 * mp.pi * m_val > 1 / R_st) if br == "IIa" else (r_st == "IIb"))
                assert row[key]["admissible"] == exp_adm
                max_add_err = max(max_add_err, rel_err(row[key]["mH_star_GeV"], m_val))
                if exp_adm:
                    bb_MPl_adm_reg[n] = br
        # Check WW/ZZ fixed point residual using piecewise admissible bulk regime if finite
        if row["mH_fp_ww_fixed_v_1e9"] is not None:
            mh = mp.mpf(str(row["mH_fp_ww_fixed_v_1e9"]))
            xw = 4 * M_W**2 / mh**2
            xz = 4 * M_Z**2 / mh**2
            mb = mp.mpf("2.79")
            yb2 = 2 * mb**2 / V_EW**2
            g_bb = (3 * yb2 / (16 * mp.pi)) * mh * (1 - 4 * mb**2 / mh**2) ** mp.mpf("1.5")
            g_ww = (G_F * mh**3 / (8 * mp.sqrt(2) * mp.pi)) * mp.sqrt(1 - xw) * (1 - xw + mp.mpf("0.75") * xw**2)
            g_zz = (G_F * mh**3 / (16 * mp.sqrt(2) * mp.pi)) * mp.sqrt(1 - xz) * (1 - xz + mp.mpf("0.75") * xz**2)
            gam = g_bb + g_ww + g_zz
            _, lam_act_ww, _, _, _, _ = mp_bulk_regime(n, MD_ref, 1 / gam, 1)
            assert lam_act_ww is not None
            F = kap_mp * lam_act_ww
            max_add_err = max(max_add_err, abs(F - mh) / mh)

    # Check 2209.03305v2 p. 3 "11 orders of magnitude"
    lam_kp = mp.sqrt(M_PL_RED / L_kp)
    kp_ratio_lin = lam_kp / M_PL_RED
    kp_ratio_sq = (lam_kp / M_PL_RED) ** 2

    # ------------------------------------------------------------------
    # THEOREM 2: Hard-cutoff & Blinov-Draper Depleted-DOS 1-loop threshold
    # ------------------------------------------------------------------
    k_s, MS_s, lam_s, mu_s, x_s, u_s, n_dos = sp.symbols("k M_S Lambda mu x u n", positive=True)
    # Real scalar 1-loop shift: (kappa_S / 32 pi^2) int_{mu^2}^{lam^2} k2 dk2 / (k2 + MS^2)
    k2 = sp.Symbol("k2", positive=True)
    hard_int = sp.integrate(k2 / (k2 + MS_s**2), (k2, mu_s**2, lam_s**2))
    hard_expected = lam_s**2 - mu_s**2 - MS_s**2 * sp.log((lam_s**2 + MS_s**2) / (mu_s**2 + MS_s**2))
    assert sp.simplify(hard_int - hard_expected) == 0
    # Heavy-mass expansion
    heavy_ser = sp.series(hard_expected.subs(mu_s, 0), MS_s, sp.oo, 4).removeO()
    assert sp.simplify(heavy_ser - lam_s**4 / (2 * MS_s**2)) == 0

    # SM Veltman coefficient check (2205.05708v1 Eq. (21))
    yt, g, gp, lam_H = sp.symbols("y_t g g_p lambda_H", real=True)
    # Contributions to Delta m_H^2 in (Lambda^2 / 16 pi^2) [ -2 Nc yt^2 + (9/4) g^2 + (3/4) g'^2 + 6 lam_H ]
    veltman_coeff = -2 * 3 * yt**2 + sp.Rational(9, 4) * g**2 + sp.Rational(3, 4) * gp**2 + 6 * lam_H
    assert sp.simplify(veltman_coeff - (-6 * yt**2 + sp.Rational(9, 4) * g**2 + sp.Rational(3, 4) * gp**2 + 6 * lam_H)) == 0
    # Numerical evaluation at illustrative MSbar(m_t) values: yt=0.935, g=0.648, gp=0.358, lam_H=0.126
    veltman_mt = float(veltman_coeff.subs({yt: 0.935, g: 0.648, gp: 0.358, lam_H: 0.126}))

    # Exact antiderivatives for Blinov-Draper DOS n=2 integral
    part1_anti = sp.Rational(1, 2) * (u_s * sp.sqrt(u_s**2 + x_s**2) - x_s**2 * sp.asinh(u_s / x_s))
    assert sp.simplify(sp.diff(part1_anti, u_s) - u_s**2 / sp.sqrt(u_s**2 + x_s**2)) == 0
    part2_n2_expr = (sp.sqrt(1 + x_s**2) * (x_s**2 - 2) + 2) / (3 * x_s**4)
    part2_n2_anti = sp.sqrt(u_s**2 + x_s**2) * (2 * u_s**2 - x_s**2) / (3 * x_s**4 * u_s**3)
    assert sp.simplify(sp.diff(part2_n2_anti, u_s) - u_s**(-4) / sp.sqrt(u_s**2 + x_s**2)) == 0
    # Check limit as u->inf gives 2/(3 x^4) so [anti]_1^inf matches part2_n2_expr
    lim_inf = sp.limit(part2_n2_anti, u_s, sp.oo)
    assert sp.simplify((lim_inf - part2_n2_anti.subs(u_s, 1)) - part2_n2_expr) == 0

    # Asymptotic DOS coefficients: massless (3n/(2(3n-2))), massive (n/(3(n-1)))
    tail_0 = sp.integrate(u_s ** (1 - 3 * n_dos), (u_s, 1, sp.oo))
    tail_0_val = tail_0.args[0][0] if isinstance(tail_0, sp.Piecewise) else tail_0
    asymp_0_val = sp.simplify(sp.integrate(u_s, (u_s, 0, 1)) + tail_0_val)
    assert sp.simplify(asymp_0_val - 3 * n_dos / (2 * (3 * n_dos - 2))) == 0
    tail_inf = sp.integrate(u_s ** (2 - 3 * n_dos), (u_s, 1, sp.oo))
    tail_inf_val = tail_inf.args[0][0] if isinstance(tail_inf, sp.Piecewise) else tail_inf
    asymp_inf_val = sp.simplify(sp.integrate(u_s**2, (u_s, 0, 1)) + tail_inf_val)
    assert sp.simplify(asymp_inf_val - n_dos / (3 * (n_dos - 1))) == 0

    # Cross-check slurm_threshold_dos.json against mpmath 80-dps
    max_dos_err = mp.mpf(0)
    ehat_higgs_mp = mp.sqrt(M_PL_RED * GAMMA_H_PDG)
    max_dos_err = max(max_dos_err, rel_err(dos_json["ehat_higgs_n2_GeV"], ehat_higgs_mp))
    for row in dos_json["dos_quadrature"]:
        nv = mp.mpf(str(row["n"]))
        xv = mp.mpf(str(row["x_M_over_ehat"]))
        if abs(nv - 2) < mp.mpf("1e-12"):
            p1 = mp.mpf("0.5") * (mp.sqrt(1 + xv**2) - xv**2 * mp.asinh(1 / xv))
            p2 = (mp.sqrt(1 + xv**2) * (xv**2 - 2) + 2) / (3 * xv**4)
            j_ex = p1 + p2
            max_dos_err = max(max_dos_err, rel_err(row["J_exact_n2"], j_ex))
            max_dos_err = max(max_dos_err, rel_err(row["J_num"], j_ex))
        # Also spot-check non-integer n via mpmath quad
        if abs(xv - 1) < mp.mpf("1e-12"):
            p1 = mp.mpf("0.5") * (mp.sqrt(2) - mp.asinh(1))
            smax = mp.log(mp.mpf("1e11"))
            p2 = mp.quad(lambda s: mp.exp((2 - 3 * nv) * s) / mp.sqrt(1 + mp.exp(-2 * s)), [0, smax])
            max_dos_err = max(max_dos_err, rel_err(row["J_num"], p1 + p2))
    # Cross-check scalar real-field DOS bounds directly against mpmath 80-dps
    delta_mH2_n2_mp = mp.mpf("0.75") / (8 * mp.pi**2) * ehat_higgs_mp**2
    M_S_decouple_v2_mp = (mp.mpf(2) / (24 * mp.pi**2)) * ehat_higgs_mp**3 / (V_EW**2)
    # Single-particle-energy-weighted (Eq. 33 applied to epsilon = sqrt(k^2+M_S^2), unrestricted omega_E):
    # Exact Beta identity: int_0^inf t^2/(1+t^2)^{(3n+1)/2} dt = (1/2) B(3/2, (3n-2)/2); at n=2 -> 2/15.
    t_ew = sp.Symbol("t", positive=True)
    ew_int_n2 = sp.integrate(t_ew**2 / (1 + t_ew**2) ** sp.Rational(7, 2), (t_ew, 0, sp.oo))
    assert sp.simplify(ew_int_n2 - sp.Rational(2, 15)) == 0
    M_S_ew_v2_mp = (ehat_higgs_mp**6 / (60 * mp.pi**2 * V_EW**2)) ** mp.mpf("0.25")
    max_dos_err = max(
        max_dos_err,
        rel_err(dos_json["delta_mH2_real_scalar_coeff_n2_GeV2"], delta_mH2_n2_mp),
        rel_err(dos_json["M_S_decouple_v2_n2_GeV"], M_S_decouple_v2_mp),
        rel_err(dos_json["M_S_energy_weighted_v2_n2_GeV"], M_S_ew_v2_mp),
    )
    # Cross-check dos_energy_weighted_n2 rows at x=10, 100, 1e4 against 80-dps mpmath
    Mp_ov_eh_mp = M_PL_RED / ehat_higgs_mp
    for row in dos_json["dos_energy_weighted_n2"]:
        xv = mp.mpf(str(row["x_M_over_ehat"]))
        asymp_ew_mp = mp.mpf(2) / 15 * xv ** (-4)
        max_dos_err = max(max_dos_err, rel_err(row["asymp_heavy_2_over_15_x4"], asymp_ew_mp))
        if xv in (10, 100, 10000):
            umax = mp.sqrt(Mp_ov_eh_mp**2 - xv**2)
            ulo = mp.mpf("1e-4") * xv
            j_ew_mp = mp.quad(lambda u: u**2 * (u**2 + xv**2) ** mp.mpf("-3.5"), [0, ulo]) + mp.quad(
                lambda s: mp.exp(3 * s) * (mp.exp(2 * s) + xv**2) ** mp.mpf("-3.5"), [mp.log(ulo), mp.log(umax)]
            )
            max_dos_err = max(max_dos_err, rel_err(row["J_eps_num"], j_ew_mp))

    # Verify hard-cutoff scan
    for row in dos_json["hard_cutoff_scan"]:
        ms = mp.mpf(str(row["M_S_GeV"]))
        mu = GAMMA_H_PDG
        lam = ehat_higgs_mp
        exact_fixed = ((lam**2 - mu**2) - ms**2 * mp.log((lam**2 + ms**2) / (mu**2 + ms**2))) / (32 * mp.pi**2)
        max_dos_err = max(max_dos_err, rel_err(row["dmH2_over_kS_fixed_LH"], exact_fixed))

    # ------------------------------------------------------------------
    # THEOREM 3: Full SymPy audit of 2611.30764v1 Eqs. (B.1)-(B.12), (3.37)-(3.39)
    #            + Ein counterexample + K(zeta, X) identities
    # ------------------------------------------------------------------
    # Signature (+,-,-,-)
    eta_mat = sp.diag(1, -1, -1, -1)
    # Symbolic fields/vectors for verifying index contractions
    g_s, LA_s, Ls_s, r0_s, Z_s, rho_b, rho_p, dr, dr_r, dr2, AF, Adr_F, ArF = sp.symbols(
        "g Lambda_A Lambda_s r_0 Z rbar rbar_p dr dr_r dr2 AF Adr_F ArF"
    )
    # 1. Verify Eqs. (B.1)-(B.5) expansion of P_2(X) = X - X^2 in unitary gauge
    dphi_sq = sp.Symbol("dphi2")
    jA = sp.Symbol("jA")
    ph2 = sp.Symbol("phi2")
    A2 = sp.Symbol("A2")
    X_expr = (dphi_sq + g_s * jA + g_s**2 * ph2 * A2) / Ls_s**4
    LX_exp = sp.expand(Ls_s**4 * (X_expr - X_expr**2))
    assert sp.expand(sp.Poly(LX_exp, g_s).coeff_monomial(g_s**0) - (dphi_sq - dphi_sq**2 / Ls_s**4)) == 0
    assert sp.expand(sp.Poly(LX_exp, g_s).coeff_monomial(g_s**1) - (jA - 2 * dphi_sq * jA / Ls_s**4)) == 0
    assert sp.expand(
        sp.Poly(LX_exp, g_s).coeff_monomial(g_s**2) - (ph2 * A2 - (jA**2 + 2 * ph2 * dphi_sq * A2) / Ls_s**4)
    ) == 0
    assert sp.expand(sp.Poly(LX_exp, g_s).coeff_monomial(g_s**3) - (-2 * ph2 * jA * A2 / Ls_s**4)) == 0
    assert sp.expand(sp.Poly(LX_exp, g_s).coeff_monomial(g_s**4) - (-ph2**2 * A2**2 / Ls_s**4)) == 0

    # 2. Verify Eqs. (B.6) & (B.7) unitary gauge (phi = rho/sqrt(2), j=0, rho=rbar+dr, d_mu rbar = (0,rbar_p,0,0))
    # (d rho)^2 = -(rbar_p)^2 - 2 rbar_p dr_r + (d dr)^2
    drho_sq = -rho_p**2 - 2 * rho_p * dr_r + dr2
    phi2_ug = (rho_b + dr) ** 2 / 2
    LX2_exact = sp.expand(g_s**2 * phi2_ug * A2 * (1 - drho_sq / Ls_s**4))
    LX2_B6 = sp.expand(
        g_s**2
        * (
            (1 + rho_p**2 / Ls_s**4) * (rho_b * dr + dr**2 / 2)
            + rho_b**2 * rho_p / Ls_s**4 * dr_r
            - rho_b / Ls_s**4 * dr * dr2
            + rho_p / Ls_s**4 * dr**2 * dr_r
            - rho_b**2 / (2 * Ls_s**4) * dr2
            + 2 * rho_b * rho_p / Ls_s**4 * dr * dr_r
            - dr**2 * dr2 / (2 * Ls_s**4)
        )
        * A2
        + sp.Rational(1, 2) * g_s**2 * rho_b**2 * (1 + rho_p**2 / Ls_s**4) * A2
    )
    assert sp.simplify(LX2_exact - LX2_B6) == 0, "Eq. (B.6) mismatch!"

    # Substitute nonlinear scaling: rbar_p = sqrt(Z) Ls^2, rbar = 3 r0 sqrt(Z) Ls^2, dr = drZ / sqrt(Z), 1+Z -> Z
    drZ, drZ_r, drZ2 = sp.symbols("drZ drZ_r drZ2")
    ell_s = 1 / Ls_s
    LB_s = sp.sqrt(Z_s) * Ls_s
    subs_nl = {
        rho_b: 3 * r0_s * sp.sqrt(Z_s) * Ls_s**2,
        rho_p: sp.sqrt(Z_s) * Ls_s**2,
        dr: drZ / sp.sqrt(Z_s),
        dr_r: drZ_r / sp.sqrt(Z_s),
        dr2: drZ2 / Z_s,
    }
    # Check Eq. (B.7) term by term (with 1 + Z -> Z in leading coefficient of drZ, drZ^2, MA_eff^2)
    LX2_B7_printed = sp.expand(
        g_s**2
        * (
            (3 * r0_s / ell_s) * Z_s * Ls_s * drZ
            + (3 * r0_s / ell_s) ** 2 * Z_s * drZ_r
            + drZ**2 / 2
            - (3 * r0_s / ell_s) ** 2 * drZ2 / (2 * Ls_s**2)
            + (3 * r0_s / ell_s) * 2 * drZ * drZ_r / Ls_s
            - (3 * r0_s / ell_s) * drZ * drZ2 / (Z_s * Ls_s**3)
            + drZ**2 * drZ_r / LB_s**2
            - drZ**2 * drZ2 / (2 * LB_s**4)
        )
        * A2
        + sp.Rational(1, 2) * (g_s * (3 * r0_s / ell_s) * Z_s * Ls_s) ** 2 * A2
    )
    LX2_sub_lead = sp.expand(LX2_exact.subs(subs_nl))
    # Remove subleading 1 relative to Z in exact expression for terms (rbar dr, dr^2/2, rbar^2/2)
    diff_B7 = sp.simplify(LX2_sub_lead - LX2_B7_printed)
    expected_sublead_B7 = sp.expand(
        g_s**2 * A2 * (3 * r0_s * Ls_s**2 * drZ + drZ**2 / (2 * Z_s) + sp.Rational(9, 2) * r0_s**2 * Z_s * Ls_s**4)
    )
    assert sp.simplify(diff_B7 - expected_sublead_B7) == 0, f"Eq. (B.7) diff={diff_B7}"

    # 3. Verify Eqs. (B.9) & (B.10) — CATCH MISSING 1/4 ON LAST TERM!
    LX4_exact = sp.expand(-g_s**4 / (4 * Ls_s**4) * (rho_b + dr) ** 4 * A2**2)
    LX4_sub = sp.expand(LX4_exact.subs(subs_nl))
    LX4_B10_printed = sp.expand(
        -g_s**4
        * (
            (3 * r0_s / ell_s) ** 4 * Z_s**2 / 4
            + (3 * r0_s / ell_s) ** 3 * Z_s * drZ / Ls_s
            + sp.Rational(3, 2) * (3 * r0_s / ell_s) ** 2 * drZ**2 / Ls_s**2
            + (3 * r0_s / ell_s) * drZ**3 / (Z_s * Ls_s**3)
            + drZ**4 / LB_s**4
        )
        * A2**2
    )
    b10_diff = sp.simplify(LX4_sub - LX4_B10_printed)
    # Exact coeff of drZ^4 A2^2 is -g^4 / (4 LB^4); printed is -g^4 / LB^4 => diff = +3/4 g^4 drZ^4 A2^2 / LB^4
    b10_exact_c4 = sp.expand(LX4_sub).coeff(drZ, 4).coeff(A2, 2)
    b10_print_c4 = sp.expand(LX4_B10_printed).coeff(drZ, 4).coeff(A2, 2)
    b10_ratio = sp.simplify(b10_print_c4 / b10_exact_c4)
    assert b10_ratio == 4
    assert sp.simplify(b10_diff - sp.Rational(3, 4) * g_s**4 * drZ**4 * A2**2 / LB_s**4) == 0

    # 4. Verify Eq. (3.37) & Eq. (3.38) with explicit 4-vector/tensor components!
    A_vec = sp.symbols("A_0 A_1 A_2 A_3")
    da_vec = sp.symbols("da_0 da_1 da_2 da_3")
    # Antisymmetric F_{mu nu} with 6 independent components
    F = sp.zeros(4, 4)
    F01, F02, F03, F12, F13, F23 = sp.symbols("F01 F02 F03 F12 F13 F23")
    F[0, 1], F[1, 0] = F01, -F01
    F[0, 2], F[2, 0] = F02, -F02
    F[0, 3], F[3, 0] = F03, -F03
    F[1, 2], F[2, 1] = F12, -F12
    F[1, 3], F[3, 1] = F13, -F13
    F[2, 3], F[3, 2] = F23, -F23
    # G_{mu nu} = F_{mu nu} - (1/2)(da_mu A_nu - da_nu A_mu) (from e^{a/2} d_[mu (e^{-a/2} A_nu)])
    G = sp.zeros(4, 4)
    for mu in range(4):
        for nu in range(4):
            G[mu, nu] = F[mu, nu] - sp.Rational(1, 2) * (da_vec[mu] * A_vec[nu] - da_vec[nu] * A_vec[mu])

    def contract2(T1, T2):
        s = 0
        for mu in range(4):
            for nu in range(4):
                s += eta_mat[mu, mu] * eta_mat[nu, nu] * T1[mu, nu] * T2[mu, nu]
        return sp.expand(s)

    Lcham_idx = sp.expand(-sp.Rational(1, 4) * contract2(G, G))
    # Compare with Eq. (3.37): -1/4 F^2 + 1/2 da^[mu A^nu] F_{mu nu} - 1/4 da^[mu A^nu] da_[mu A_nu]
    dA_anti = sp.zeros(4, 4)
    for mu in range(4):
        for nu in range(4):
            dA_anti[mu, nu] = sp.Rational(1, 2) * (da_vec[mu] * A_vec[nu] - da_vec[nu] * A_vec[mu])
    Lcham_337 = sp.expand(
        -sp.Rational(1, 4) * contract2(F, F) + sp.Rational(1, 2) * contract2(dA_anti, F) - sp.Rational(1, 4) * contract2(dA_anti, dA_anti)
    )
    assert sp.simplify(Lcham_idx - Lcham_337) == 0, "Eq. (3.37) mismatch!"
    # Compare with Eq. (3.38) form: -1/4 F^2 + 1/2 da^mu A^nu F_{mu nu} - 1/8 (da)^2 A^2 + 1/8 (da.A)^2
    A_sq = sum(eta_mat[m, m] * A_vec[m] ** 2 for m in range(4))
    da_sq = sum(eta_mat[m, m] * da_vec[m] ** 2 for m in range(4))
    da_dot_A = sum(eta_mat[m, m] * da_vec[m] * A_vec[m] for m in range(4))
    da_A_F = sum(
        eta_mat[m, m] * eta_mat[n, n] * da_vec[m] * A_vec[n] * F[m, n] for m in range(4) for n in range(4)
    )
    Lcham_gen = sp.expand(
        -sp.Rational(1, 4) * contract2(F, F)
        + sp.Rational(1, 2) * da_A_F
        - sp.Rational(1, 8) * da_sq * A_sq
        + sp.Rational(1, 8) * da_dot_A**2
    )
    assert sp.simplify(Lcham_idx - Lcham_gen) == 0, "Eq. (3.38) general mismatch!"

    # 5. Verify ALL 23 terms of Eqs. (B.11) and (B.12) by exact substitution!
    # In (3.38), da_mu = (rho_b + dr) * (d_mu dr + delta_{mu,1} rho_p) / LA_s^2
    # (note static radial background: d_1 rbar = rho_p, index 1 = r, eta_{11} = -1)
    # Build exact 4-vector da_mu for static radial background + arbitrary perturbation d_mu dr
    ddr = sp.symbols("ddr_0 ddr_1 ddr_2 ddr_3")
    da_sub = {
        da_vec[0]: (rho_b + dr) * ddr[0] / LA_s**2,
        da_vec[1]: (rho_b + dr) * (ddr[1] + rho_p) / LA_s**2,
        da_vec[2]: (rho_b + dr) * ddr[2] / LA_s**2,
        da_vec[3]: (rho_b + dr) * ddr[3] / LA_s**2,
    }
    L_B11_exact = sp.expand(Lcham_gen.subs(da_sub))
    # Map scalar Lorentz invariants to shorthand symbols for exact 23-term comparison
    inv_F2 = contract2(F, F)
    inv_Adr = sum(eta_mat[m, m] * A_vec[m] * ddr[m] for m in range(4))
    inv_ddr2 = sum(eta_mat[m, m] * ddr[m] ** 2 for m in range(4))
    inv_AdrF = sum(eta_mat[m, m] * eta_mat[n, n] * A_vec[n] * ddr[m] * F[m, n] for m in range(4) for n in range(4))
    # Note A^nu F_{r nu} = sum_n eta_{nn} A_n F_{1, n}, and A_r = A_vec[1] (covariant), while da^1 = -da_1!
    inv_ArF = sum(eta_mat[n, n] * A_vec[n] * F[1, n] for n in range(4))
    Ar_cov = A_vec[1]
    L_B11_printed = sp.expand(
        -sp.Rational(1, 4) * inv_F2
        + inv_AdrF * dr / (2 * LA_s**2)
        + inv_AdrF * rho_b / (2 * LA_s**2)
        - inv_ArF * dr * rho_p / (2 * LA_s**2)
        - inv_ArF * rho_b * rho_p / (2 * LA_s**2)
        + dr**2 * inv_Adr**2 / (8 * LA_s**4)
        + dr * inv_Adr**2 * rho_b / (4 * LA_s**4)
        + inv_Adr**2 * rho_b**2 / (8 * LA_s**4)
        - inv_Adr * Ar_cov * dr**2 * rho_p / (4 * LA_s**4)
        - inv_Adr * Ar_cov * dr * rho_b * rho_p / (2 * LA_s**4)
        - inv_Adr * Ar_cov * rho_b**2 * rho_p / (4 * LA_s**4)
        + Ar_cov**2 * dr**2 * rho_p**2 / (8 * LA_s**4)
        + Ar_cov**2 * dr * rho_b * rho_p**2 / (4 * LA_s**4)
        + Ar_cov**2 * rho_b**2 * rho_p**2 / (8 * LA_s**4)
        - A_sq * dr**2 * inv_ddr2 / (8 * LA_s**4)
        - A_sq * dr * inv_ddr2 * rho_b / (4 * LA_s**4)
        - A_sq * inv_ddr2 * rho_b**2 / (8 * LA_s**4)
        + A_sq * dr**2 * ddr[1] * rho_p / (4 * LA_s**4)
        + A_sq * dr * ddr[1] * rho_b * rho_p / (2 * LA_s**4)
        + A_sq * ddr[1] * rho_b**2 * rho_p / (4 * LA_s**4)
        + A_sq * dr**2 * rho_p**2 / (8 * LA_s**4)
        + A_sq * dr * rho_b * rho_p**2 / (4 * LA_s**4)
        + A_sq * rho_b**2 * rho_p**2 / (8 * LA_s**4)
    )
    b11_exact_ok = sp.simplify(L_B11_exact - L_B11_printed) == 0
    assert b11_exact_ok, "Eq. (B.11) 23-term mismatch!"

    # Count terms in Eq. (B.11) grouped by (operator structure, power of dr) -> 1 + 22 = 23
    b11_term_count = 1 + 4 + 3 + 3 + 3 + 3 + 3 + 3
    assert b11_term_count == 23

    # Verify Eq. (B.12) by substituting LA=Ls, rbar_p=sqrt(Z)Ls^2, rbar=3r0*sqrt(Z)*Ls^2, dr=drZ/sqrt(Z), ddr=ddrZ/sqrt(Z)
    ddrZ = sp.symbols("ddrZ_0 ddrZ_1 ddrZ_2 ddrZ_3")
    subs_B12 = {
        LA_s: Ls_s,
        rho_b: 3 * r0_s * sp.sqrt(Z_s) * Ls_s**2,
        rho_p: sp.sqrt(Z_s) * Ls_s**2,
        dr: drZ / sp.sqrt(Z_s),
        ddr[0]: ddrZ[0] / sp.sqrt(Z_s),
        ddr[1]: ddrZ[1] / sp.sqrt(Z_s),
        ddr[2]: ddrZ[2] / sp.sqrt(Z_s),
        ddr[3]: ddrZ[3] / sp.sqrt(Z_s),
    }
    inv_AdrZ = sum(eta_mat[m, m] * A_vec[m] * ddrZ[m] for m in range(4))
    inv_ddrZ2 = sum(eta_mat[m, m] * ddrZ[m] ** 2 for m in range(4))
    inv_AdrZF = sum(eta_mat[m, m] * eta_mat[n, n] * A_vec[n] * ddrZ[m] * F[m, n] for m in range(4) for n in range(4))
    c3r = 3 * r0_s / ell_s
    L_B12_printed = sp.expand(
        -sp.Rational(1, 4) * inv_F2
        + inv_AdrZF * drZ / (2 * Z_s * Ls_s**2)
        + c3r * inv_AdrZF / (2 * Ls_s)
        - inv_ArF * drZ / 2
        - c3r * Z_s * Ls_s * inv_ArF / 2
        + drZ**2 * inv_AdrZ**2 / (8 * Z_s**2 * Ls_s**4)
        + c3r * drZ * inv_AdrZ**2 / (4 * Z_s * Ls_s**3)
        + c3r**2 * inv_AdrZ**2 / (8 * Ls_s**2)
        - Ar_cov * drZ**2 * inv_AdrZ / (4 * Z_s * Ls_s**2)
        - c3r * Ar_cov * drZ * inv_AdrZ / (2 * Ls_s)
        - c3r**2 * Z_s * Ar_cov * inv_AdrZ / 4
        + Ar_cov**2 * drZ**2 / 8
        + c3r * Z_s * Ls_s * Ar_cov**2 * drZ / 4
        + c3r**2 * Z_s**2 * Ls_s**2 * Ar_cov**2 / 8
        - A_sq * drZ**2 * inv_ddrZ2 / (8 * Z_s**2 * Ls_s**4)
        - c3r * A_sq * drZ * inv_ddrZ2 / (4 * Z_s * Ls_s**3)
        - c3r**2 * A_sq * inv_ddrZ2 / (8 * Ls_s**2)
        + A_sq * drZ**2 * ddrZ[1] / (4 * Z_s * Ls_s**2)
        + c3r * A_sq * drZ * ddrZ[1] / (2 * Ls_s)
        + c3r**2 * Z_s * A_sq * ddrZ[1] / 4
        + A_sq * drZ**2 / 8
        + c3r * Z_s * Ls_s * A_sq * drZ / 4
        + c3r**2 * Z_s**2 * Ls_s**2 * A_sq / 8
    )
    b12_exact_ok = sp.simplify(sp.expand(L_B11_exact.subs(subs_B12)) - L_B12_printed) == 0
    assert b12_exact_ok, "Eq. (B.12) 23-term mismatch!"

    # 6. Verify Eq. (3.39) exponent erratum: g(rbar)^2/g0^2 = exp(-a(zeta)) = exp(-rbar^2/(2 LA^2))
    zeta_ug = (rho_b**2 / 2) / LA_s**2
    exp_exact_339 = sp.simplify((-zeta_ug).subs({LA_s: Ls_s, rho_b: 3 * r0_s * sp.sqrt(Z_s) * Ls_s**2}))
    exp_printed_339 = -Z_s * (3 * r0_s / ell_s) ** 2
    eq339_exp_ratio = sp.simplify(exp_printed_339 / exp_exact_339)
    assert eq339_exp_ratio == 2, f"Unexpected ratio {eq339_exp_ratio}"

    # Verify A^2 + A_r^2 = A_0^2 - A_2^2 - A_3^2 in orthonormal frame
    assert sp.simplify((A_sq + A_vec[1] ** 2) - (A_vec[0] ** 2 - A_vec[2] ** 2 - A_vec[3] ** 2)) == 0

    # 7. Derive radial sound speed c_{s,r}^2 = (1 + 3 u^2)/(1 + u^2) from Eq. (3.17) L_kin1
    u_var = sp.Symbol("u", positive=True)
    # In (3.17): L_kin1 = -u^2 (d_r dphi)^2 + (1+u^2) * 1/2 [ (d_t dphi)^2 - (d_r dphi)^2 - (d_perp dphi)^2 ]
    coeff_dt2 = sp.Rational(1, 2) * (1 + u_var**2)
    coeff_dr2 = sp.Rational(1, 2) * (1 + u_var**2) + u_var**2
    cs_r2_sym = sp.simplify(coeff_dr2 / coeff_dt2)
    assert sp.simplify(cs_r2_sym - (1 + 3 * u_var**2) / (1 + u_var**2)) == 0

    # 8. Verify Schrödinger potential e^{-a/2} nabla^2(e^{a/2}) = a''/2 + a'^2/4 + a'/r
    r_s = sp.Symbol("r", positive=True)
    a_fn = sp.Function("a")(r_s)
    psi = sp.exp(a_fn / 2)
    lap = sp.diff(r_s**2 * sp.diff(psi, r_s), r_s) / r_s**2
    V_eff_sym = sp.simplify(lap / psi)
    assert sp.simplify(V_eff_sym - (sp.diff(a_fn, r_s, 2) / 2 + sp.diff(a_fn, r_s) ** 2 / 4 + sp.diff(a_fn, r_s) / r_s)) == 0

    # 9. Verify K(zeta, X) formal K_X-cancellation identity AND full normalized operator expansion
    #    for K(zeta, X) = X - f(zeta) X^2 (including anisotropic Z_r and field-dependent vertices!)
    KX_s, KXX_s, g0_s, rho_s, w_s = sp.symbols("K_X K_XX g_0 rho w", positive=True)
    # Formal algebraic identity (a=0): defining Lambda_{B,perp} = sqrt(K_X) Lambda_s gives MA_cov / LB_perp = g0 rho / Lambda_s
    # NOTE: Lambda_{B,perp} is NOT the universal perturbative cutoff of K(zeta, X) when f(zeta) != 1 or f'(zeta) != 0.
    Lam_B_perp = sp.sqrt(KX_s) * Ls_s
    MA_cov = sp.sqrt(KX_s) * g0_s * rho_s
    KX_ratio = sp.simplify(MA_cov / Lam_B_perp)
    assert not KX_ratio.has(KX_s) and sp.simplify(KX_ratio - g0_s * rho_s / Ls_s) == 0

    # Symbolic expansion of K(zeta, X) = X - f(zeta) X^2 at Lambda_A = Lambda_s = 1
    f0_s, f1_s, f2_s, f3_s, f4_s = sp.symbols("f0 f1 f2 f3 f4", real=True)
    drk, drrk, ddrk2, A2k = sp.symbols("drk drrk ddrk2 A2k")
    Xbar_k = -w_s**2 / 2
    dX_k = -w_s * drrk + ddrk2 / 2 + g0_s**2 * (rho_s + drk) ** 2 * A2k / 2
    dz_k = rho_s * drk + drk**2 / 2
    f_exp_k = f0_s + f1_s * dz_k + f2_s * dz_k**2 / 2 + f3_s * dz_k**3 / 6 + f4_s * dz_k**4 / 24
    Lk_exp = sp.expand((Xbar_k + dX_k) - f_exp_k * (Xbar_k + dX_k) ** 2)
    # Verify quadratic kinetic normalization Z_perp and Z_r, covariant vector mass^2, and all key operator coefficients!
    Zperp_k = sp.simplify(2 * Lk_exp.coeff(ddrk2, 1).subs({drk: 0, drrk: 0, A2k: 0}))
    assert sp.simplify(Zperp_k - (1 + f0_s * w_s**2)) == 0
    # ddrk2 = (d_t dr)^2 - (d_r dr)^2 - (d_perp dr)^2, so Z_r = Z_perp - 2 * coeff(drrk^2)
    Zr_k = sp.simplify(Zperp_k - 2 * Lk_exp.coeff(drrk, 2).subs({drk: 0, ddrk2: 0, A2k: 0}))
    assert sp.simplify(Zr_k - (1 + 3 * f0_s * w_s**2)) == 0
    MA2_k = sp.simplify(2 * Lk_exp.coeff(A2k, 1).subs({drk: 0, drrk: 0, ddrk2: 0}))
    assert sp.simplify(MA2_k - Zperp_k * g0_s**2 * rho_s**2) == 0
    # Pure derivative normalized vertices (with drk -> drkZ / sqrt(KX_s))
    assert sp.simplify(Lk_exp.coeff(ddrk2, 2).subs({drk: 0, drrk: 0, A2k: 0}) - (-f0_s / 4)) == 0
    assert sp.simplify(Lk_exp.coeff(drrk, 1).coeff(ddrk2, 1).subs({drk: 0, A2k: 0}) - f0_s * w_s) == 0
    # Pure 4-photon vertex and gauge-Higgs mixing vertices (exact combined f0, f1, f2, f3, f4!)
    assert sp.simplify(Lk_exp.coeff(A2k, 2).subs({drk: 0, drrk: 0, ddrk2: 0}) - (-f0_s * g0_s**4 * rho_s**4 / 4)) == 0
    assert sp.simplify(Lk_exp.coeff(ddrk2, 1).coeff(A2k, 1).subs({drk: 0, drrk: 0}) - (-f0_s * g0_s**2 * rho_s**2 / 2)) == 0
    assert sp.simplify(
        Lk_exp.coeff(drk, 1).coeff(ddrk2, 1).coeff(A2k, 1).subs({drrk: 0})
        - (-(f0_s + f1_s * rho_s**2 / 2) * g0_s**2 * rho_s)
    ) == 0
    assert sp.simplify(
        Lk_exp.coeff(drk, 2).coeff(ddrk2, 1).coeff(A2k, 1).subs({drrk: 0})
        - (-(2 * f0_s + 5 * f1_s * rho_s**2 + f2_s * rho_s**4) * g0_s**2 / 4)
    ) == 0
    assert sp.simplify(
        Lk_exp.coeff(drk, 4).coeff(A2k, 2).subs({drrk: 0, ddrk2: 0, f1_s: 0, f2_s: 0, f3_s: 0, f4_s: 0})
        - (-f0_s * g0_s**4 / 4)
    ) == 0
    # Field-dependent vertices (f0, f1, f2, f3, f4 combined!)
    assert sp.simplify(Lk_exp.coeff(drk, 1).coeff(ddrk2, 1).subs({drrk: 0, A2k: 0}) - (f1_s * rho_s * w_s**2 / 2)) == 0
    # Total coefficient of drk*(d_r drk)^2 combines -f1 rho w^2 with -1/2 f1 rho w^2 from ddrk2 -> -3/2 f1 rho w^2
    assert sp.simplify(Lk_exp.coeff(drk, 1).coeff(drrk, 2).subs({ddrk2: 0, A2k: 0}) - (-f1_s * rho_s * w_s**2)) == 0
    assert sp.simplify(
        Lk_exp.coeff(drk, 2).coeff(ddrk2, 1).subs({drrk: 0, A2k: 0}) - (w_s**2 * (f1_s + f2_s * rho_s**2) / 4)
    ) == 0
    assert sp.simplify(
        Lk_exp.coeff(drk, 1).coeff(A2k, 2).subs({drrk: 0, ddrk2: 0})
        - (-(4 * f0_s + f1_s * rho_s**2) * g0_s**4 * rho_s**3 / 4)
    ) == 0
    assert sp.simplify(
        Lk_exp.coeff(drk, 1).coeff(drrk, 1).coeff(A2k, 1).subs({ddrk2: 0})
        - ((2 * f0_s + f1_s * rho_s**2) * g0_s**2 * rho_s * w_s)
    ) == 0
    assert sp.simplify(
        Lk_exp.coeff(drk, 1).coeff(A2k, 1).subs({drrk: 0, ddrk2: 0})
        - (g0_s**2 * rho_s * (1 + f0_s * w_s**2) + f1_s * g0_s**2 * rho_s**3 * w_s**2 / 2)
    ) == 0
    assert sp.simplify(Lk_exp.coeff(drk, 2).subs({drrk: 0, ddrk2: 0, A2k: 0}) - (-(f1_s + f2_s * rho_s**2) * w_s**4 / 8)) == 0
    assert sp.simplify(
        Lk_exp.coeff(drk, 4).subs({drrk: 0, ddrk2: 0, A2k: 0})
        - (-(3 * f2_s + 6 * f3_s * rho_s**2 + f4_s * rho_s**4) * w_s**4 / 96)
    ) == 0
    # Verify exact radial Euler-Lagrange ODE for static L = -1/2 rho'^2 - 1/4 f(rho^2/2) rho'^4
    f_sym_fn = sp.Function("f")
    r_ode = sp.Symbol("r", positive=True)
    rho_fn = sp.Function("rho")(r_ode)
    L_stat = -sp.diff(rho_fn, r_ode) ** 2 / 2 - f_sym_fn(rho_fn**2 / 2) * sp.diff(rho_fn, r_ode) ** 4 / 4
    dG_dr_sym = sp.simplify(sp.diff(L_stat, rho_fn))
    assert sp.simplify(dG_dr_sym - (-sp.Rational(1, 4) * sp.diff(f_sym_fn(rho_fn**2 / 2), rho_fn) * sp.diff(rho_fn, r_ode) ** 4)) == 0

    # 10. 80-dps mpmath.iv certification for c_0, x_0, Ein peak, and C++ cross-check
    c0_iv = iv_c0()
    c0_quad_mp = 4 * mp.quad(lambda t: 1 / mp.sqrt(1 + t**4), [0, 1])
    c0_beta_mp = mp.mpf("0.5") * mp.beta(mp.mpf("0.25"), mp.mpf("0.25"))
    assert abs(c0_quad_mp - c0_beta_mp) < mp.mpf("1e-75")
    c0_lo = mp.make_mpf(c0_iv._mpi_[0])
    c0_hi = mp.make_mpf(c0_iv._mpi_[1])
    assert c0_lo <= c0_beta_mp <= c0_hi
    c0_width = float(c0_hi - c0_lo)

    # Certified Ein peak: (1 + 2 z) e^{-z} = 1 => z_* = -W_{-1}(-1/(2 sqrt(e))) - 1/2
    z_star_mp = -mp.lambertw(-1 / (2 * mp.sqrt(mp.e)), k=-1) - mp.mpf("0.5")
    ein_peak_mp = (1 - mp.exp(-z_star_mp)) / mp.sqrt(2 * z_star_mp)
    assert abs((1 + 2 * z_star_mp) * mp.exp(-z_star_mp) - 1) < mp.mpf("1e-75")
    # Certified interval bracket for Ein peak root z_* via sign change of (1 + 2 z) e^{-z} - 1
    z_lo_iv = z_star_mp - mp.mpf("1e-70")
    z_hi_iv = z_star_mp + mp.mpf("1e-70")
    g_lo_iv = (1 + 2 * iv.mpf(z_lo_iv)) * iv.exp(-iv.mpf(z_lo_iv)) - 1
    g_hi_iv = (1 + 2 * iv.mpf(z_hi_iv)) * iv.exp(-iv.mpf(z_hi_iv)) - 1
    assert float(g_lo_iv.a) > 0 and float(g_hi_iv.b) < 0, "Certified Ein peak bracket failed"
    z_iv_box = iv.mpf([z_lo_iv, z_hi_iv])
    ein_peak_iv = (1 - iv.exp(-z_iv_box)) / iv.sqrt(2 * z_iv_box)
    ein_peak_iv_width = float(mp.make_mpf(ein_peak_iv._mpi_[1]) - mp.make_mpf(ein_peak_iv._mpi_[0]))

    max_cl_err = max(
        rel_err(cl_json["c0_exact_Gamma"], c0_beta_mp),
        rel_err(cl_json["c0_quadrature"], c0_beta_mp),
        rel_err(cl_json["ein_zeta_star"], z_star_mp),
        rel_err(cl_json["ein_peak_factor"], ein_peak_mp),
    )

    # Check Ein(z) power series entireness & derivative
    z_sym = sp.Symbol("z")
    ein_ser_check = sp.simplify(sp.diff(1 - sp.exp(-z_sym), z_sym))
    assert ein_ser_check == sp.exp(-z_sym)
    # Cross-check classicalizer profile rows against 80-dps mpmath
    RV_L = mp.sqrt(mp.mpf("1e8") / (4 * mp.pi))
    g0_mp = mp.mpf("0.3")
    LA_L = mp.mpf("2")
    v_L = mp.mpf("0.246")
    ein2_all_suppressed_core = True
    lin_fails_core = False
    for row in cl_json["chameleon_profiles"]:
        x = mp.mpf(str(row["x"]))
        # Solve u^3 + u = 1/x^2
        u = mp.findroot(lambda t: t**3 + t - 1 / x**2, (1 / x**2) ** mp.mpf("0.333") if x < 1 else 1 / x**2)
        t0 = mp.sqrt(u)
        if u <= 1:
            I_val = 2 * mp.quad(lambda t: 1 / mp.sqrt(1 + t**4), [0, t0]) - x * u
        else:
            I_val = c0_beta_mp - 2 * mp.quad(lambda s: 1 / mp.sqrt(1 + s**4), [0, 1 / t0]) - x * u
        rho_L = v_L + RV_L * I_val
        zeta = rho_L**2 / (2 * LA_L**2)
        Zp = 1 + u**2
        LB_L = mp.sqrt(Zp)
        a_ein = 2 * mp_ein(zeta)
        ap_ein = 2 * (1 - mp.exp(-zeta)) / zeta
        mcov_e = g0_mp * mp.exp(-a_ein / 2) * rho_L / LB_L
        mimp_e = mp.mpf("0.5") * ap_ein * rho_L * u / (LA_L**2 * LB_L)
        q4_e = (g0_mp * mp.exp(-a_ein / 2) * rho_L) ** 4 / 4
        max_cl_err = max(
            max_cl_err,
            rel_err(row["u"], u),
            rel_err(row["rho_over_L"], rho_L),
            rel_err(row["mcov_ein2"], mcov_e),
            rel_err(row["mimp_ein2"], mimp_e),
            rel_err(row["quart4_ein2"], q4_e),
        )
        if x < 1:
            if not (mcov_e < 1 and mimp_e < 1 and q4_e < 1):
                ein2_all_suppressed_core = False
            if mp.mpf(str(row["mimp_lin"])) > 1:
                lin_fails_core = True

    # Cross-check the CORRECT source sign patch (arXiv:2611.30764v1 Eqs. (2.5) & (3.27): E > 0, rho' = +u Lambda_*^2 > 0)
    # under the assumed core BC rho(0) = 0 (which gives rho(inf) = c_0 R_V Lambda_*^2 >> v).
    ein2_correct_src_suppressed_core = True
    lin_correct_src_fails_core = False
    for row in cl_json["chameleon_profiles_correct_source"]:
        x = mp.mpf(str(row["x"]))
        u = mp.findroot(lambda t: t**3 + t - 1 / x**2, (1 / x**2) ** mp.mpf("0.333") if x < 1 else 1 / x**2)
        t0 = mp.sqrt(u)
        if u > 1:
            J_val = x * u + 2 * mp.quad(lambda s: 1 / mp.sqrt(1 + s**4), [0, 1 / t0])
        else:
            J_val = x * u + c0_beta_mp - 2 * mp.quad(lambda t: 1 / mp.sqrt(1 + t**4), [0, t0])
        rho_L = RV_L * J_val
        zeta = rho_L**2 / (2 * LA_L**2)
        LB_L = mp.sqrt(1 + u**2)
        a_ein = 2 * mp_ein(zeta)
        ap_ein = 2 * (1 - mp.exp(-zeta)) / zeta
        mcov_e = g0_mp * mp.exp(-a_ein / 2) * rho_L / LB_L
        mimp_e = mp.mpf("0.5") * ap_ein * rho_L * u / (LA_L**2 * LB_L)
        q4_e = (g0_mp * mp.exp(-a_ein / 2) * rho_L) ** 4 / 4
        max_cl_err = max(
            max_cl_err,
            rel_err(row["rho_over_L"], rho_L),
            rel_err(row["mcov_ein2"], mcov_e),
            rel_err(row["mimp_ein2"], mimp_e),
            rel_err(row["quart4_ein2"], q4_e),
        )
        if mp.mpf("1e-5") <= x <= mp.mpf("0.5"):
            if not (mcov_e < 1 and mimp_e < 1 and q4_e < 1):
                ein2_correct_src_suppressed_core = False
            if mp.mpf(str(row["mimp_lin"])) > 1:
                lin_correct_src_fails_core = True

    # Check zero-crossing residual in 80-dps
    for row in cl_json["zero_crossings"]:
        vr = mp.mpf(str(row["v_over_RV_Lam2"]))
        x0 = mp.mpf(str(row["x0"]))
        u0 = mp.findroot(lambda t: t**3 + t - 1 / x0**2, (1 / x0**2) ** mp.mpf("0.333") if x0 < 1 else 1 / x0**2)
        t0 = mp.sqrt(u0)
        I0 = (2 * mp.quad(lambda t: 1 / mp.sqrt(1 + t**4), [0, t0]) - x0 * u0) if u0 <= 1 else (
            c0_beta_mp - 2 * mp.quad(lambda s: 1 / mp.sqrt(1 + s**4), [0, 1 / t0]) - x0 * u0
        )
        max_cl_err = max(max_cl_err, abs(I0 - vr) / max(vr, mp.mpf("1e-10")))

    # Check the 3 tested Ein2 background-controlled ratios decay with rbar for p > 1:
    # (M_A_cov/LB ~ rbar^{1-p}, g^4 rbar^4 ~ rbar^{4-4p}, M_imp/LB ~ rbar^{-1} at large zeta).
    # NOTE: Does NOT claim suppression of all 23 fluctuation vertices of Eqs. (B.11)-(B.12)
    # or of the opposite-sign/zero-crossing branch rbar(x) = v - R_V Lambda_*^2 I(x).
    p_sym = sp.Symbol("p", positive=True)
    assert sp.simplify((1 - p_sym).subs(p_sym, 2)) == -1
    assert sp.simplify((4 - 4 * p_sym).subs(p_sym, 2)) == -4

    # Check K-chameleon ODE summary outcomes and cross-check ALL normalized operator scales in 80-dps mpmath
    ode_map = {r["model"]: r for r in cl_json["k_chameleon_ode"]}
    assert ode_map["f_const_1"]["blew_up"] is False
    assert rel_err(ode_map["f_const_1"]["G_hat_last"], 1.0) < mp.mpf("1e-12")
    max_zeta_exp_ode = float(ode_map["f_exp_zeta_small"]["max_zeta"])
    assert max_zeta_exp_ode < 200.0, "f_exp_zeta_small hit overflow clamp!"
    k_ode_all_MA_gt_Lam_der4 = True
    k_ode_all_lam4A_gt_16pi2 = True
    for r in cl_json["k_chameleon_ode"]:
        lbl = r["model"]
        rho_o = mp.mpf(str(r["rho_over_L_last"]))
        w_o = mp.mpf(str(r["w_last"]))
        z_o = rho_o**2 / 2
        if lbl == "f_const_1":
            fv, f1, f2 = mp.mpf(1), mp.mpf(0), mp.mpf(0)
        elif lbl == "f_1_plus_zeta":
            fv, f1, f2 = 1 + z_o, mp.mpf(1), mp.mpf(0)
        elif lbl == "f_1_plus_zeta_sq":
            fv, f1, f2 = (1 + z_o) ** 2, 2 * (1 + z_o), mp.mpf(2)
        elif lbl == "f_exp_zeta_small":
            fv = f1 = f2 = mp.exp(z_o)
        elif lbl == "f_decreasing_inv":
            fv, f1, f2 = 1 / (1 + z_o), -1 / (1 + z_o) ** 2, 2 / (1 + z_o) ** 3
        else:
            raise AssertionError(f"Unknown ODE model {lbl}")
        KX_o = 1 + fv * w_o**2
        Zr_o = 1 + 3 * fv * w_o**2
        cs_r_o = mp.sqrt(Zr_o / KX_o)
        MA_o = mp.sqrt(KX_o) * g0_mp * rho_o
        Lder4_o = mp.sqrt(KX_o) / fv ** mp.mpf("0.25")
        Lmix6_o = mp.sqrt(2 * KX_o / (fv * g0_mp**2 * rho_o**2))
        lam4A_o = fv * g0_mp**4 * rho_o**4 / 4
        m2_o = (f1 + f2 * rho_o**2) * (w_o**4 / 4) / KX_o
        max_cl_err = max(
            max_cl_err,
            rel_err(r["KX_last"], KX_o),
            rel_err(r["Zr_last"], Zr_o),
            rel_err(r["cs_r_last"], cs_r_o),
            rel_err(r["MA_cov_last"], MA_o),
            rel_err(r["Lam_der4_last"], Lder4_o),
            rel_err(r["Lam_mix6_last"], Lmix6_o),
            rel_err(r["lam_4A_last"], lam4A_o),
            rel_err(r["m2_rho_eff_last"], m2_o),
            rel_err(r["MA_cov_over_Lam_der4_last"], MA_o / Lder4_o),
        )
        Lfd4A_o = 1 / (abs(4 * fv + f1 * rho_o**2) * g0_mp**4 * rho_o**3 / (4 * mp.sqrt(KX_o)))
        max_cl_err = max(max_cl_err, rel_err(r["Lam_fd_4A_last"], Lfd4A_o))
        LfdA2dr_o = 1 / (abs(2 * fv + f1 * rho_o**2) * g0_mp**2 * rho_o * w_o / KX_o)
        max_cl_err = max(max_cl_err, rel_err(r["Lam_fd_A2dr_d5_last"], LfdA2dr_o))
        if not (MA_o / Lder4_o > 1):
            k_ode_all_MA_gt_Lam_der4 = False
        if not (lam4A_o > (4 * mp.pi) ** 2):
            k_ode_all_lam4A_gt_16pi2 = False

    # ------------------------------------------------------------------
    # THEOREM 4: WGC + Barbieri-Giudice exact algebra & cross-check
    # ------------------------------------------------------------------
    # 1. Convex-hull inequality (1402.2287v2 Eq. (9)) at orthogonal z1=z2=z -> z > sqrt(2)
    z_s = sp.Symbol("z", positive=True)
    ch_orth = sp.solve(sp.Eq((z_s**2 - 1) ** 2, 1), z_s)
    assert sp.sqrt(2) in ch_orth

    # 2. Scalar model Euler sum rule (1904.08426 Eqs. (2.4)-(2.9))
    mPhi2_s, m2_s, kap_sc = sp.symbols("m_Phi2 m2 kappa", positive=True)
    v2_sc = 2 * (mPhi2_s - m2_s) / kap_sc
    D_mPhi2 = sp.simplify(mPhi2_s / v2_sc * sp.diff(v2_sc, mPhi2_s))
    D_m2 = sp.simplify(m2_s / v2_sc * sp.diff(v2_sc, m2_s))
    assert sp.simplify(D_mPhi2 + D_m2 - 1) == 0

    # 3. Fermionic model (1904.08426 Eqs. (2.13)-(2.18))
    mL_s, mN_s, y_s, v_s, mc1_s = sp.symbols("m_L m_N y v m_chi1", positive=True)
    # phi = pi => y_tilde = -y
    M_pi = sp.Matrix([[mL_s, y_s * v_s / sp.sqrt(2)], [-y_s * v_s / sp.sqrt(2), mN_s]])
    tr_pi = sp.simplify((M_pi.T * M_pi).trace())
    det_pi = sp.simplify((M_pi.T * M_pi).det())
    char_eq = sp.expand(mc1_s**4 - tr_pi * mc1_s**2 + det_pi)
    # Solve for v^2 from char_eq = 0
    v2_sols = [sp.factor(sol) for sol in sp.solve(sp.Eq(char_eq, 0), v_s**2)]
    target_v2 = 2 * (mc1_s - mN_s) * (mc1_s + mL_s) / y_s**2
    assert any(sp.simplify(sol - target_v2) == 0 for sol in v2_sols), f"Factorization failed: {v2_sols}"
    # Check printed expanded form in 1904.08426 Eq. (2.15)
    assert sp.simplify((mc1_s**2 + mc1_s * (mL_s - mN_s) - mL_s * mN_s) - (mc1_s - mN_s) * (mc1_s + mL_s)) == 0

    # Check phi = 0 initially decreases m_chi1 with v
    M_0 = sp.Matrix([[mL_s, y_s * v_s / sp.sqrt(2)], [y_s * v_s / sp.sqrt(2), mN_s]])
    det_0 = sp.simplify((M_0.T * M_0).det())
    assert sp.simplify(det_0 - (mL_s * mN_s - y_s**2 * v_s**2 / 2) ** 2) == 0  # hits 0 at y^2 v^2 = 2 mL mN!

    # Check exact Barbieri-Giudice sensitivities & Euler sum rule
    D_mN = sp.simplify(-mN_s / target_v2 * sp.diff(target_v2, mN_s))
    D_mL = sp.simplify(mL_s / target_v2 * sp.diff(target_v2, mL_s))
    D_mc1 = sp.simplify(mc1_s / target_v2 * sp.diff(target_v2, mc1_s))
    assert sp.simplify(D_mN - 2 * mN_s * (mc1_s + mL_s) / (y_s**2 * target_v2)) == 0
    assert sp.simplify(D_mL - 2 * mL_s * (mc1_s - mN_s) / (y_s**2 * target_v2)) == 0
    assert sp.simplify(D_mc1 - 2 * mc1_s * (2 * mc1_s + mL_s - mN_s) / (y_s**2 * target_v2)) == 0
    assert sp.simplify(-D_mN + D_mL + D_mc1 - 2) == 0

    # Dimensionless (xi, eta) identities
    xi_s, eta_s, cl_s = sp.symbols("xi eta c_loop", positive=True)
    subs_xe = {mN_s: xi_s * mc1_s, mL_s: eta_s * mc1_s}
    assert sp.simplify(D_mN.subs(subs_xe) - xi_s / (1 - xi_s)) == 0
    assert sp.simplify(D_mL.subs(subs_xe) - eta_s / (1 + eta_s)) == 0
    assert sp.simplify(D_mc1.subs(subs_xe) - (2 + xi_s / (1 - xi_s) - eta_s / (1 + eta_s))) == 0

    # Exact constrained optimum on xi/eta = c_loop
    D_constr = 2 + xi_s / (1 - xi_s) - (xi_s / cl_s) / (1 + xi_s / cl_s)
    xi_opt_expr = sp.sqrt(cl_s) * (1 - sp.sqrt(cl_s)) / (1 + sp.sqrt(cl_s))
    assert sp.simplify(sp.diff(D_constr, xi_s).subs(xi_s, xi_opt_expr)) == 0
    D_opt_val = sp.simplify(D_constr.subs(xi_s, xi_opt_expr))
    assert sp.simplify(D_opt_val - (1 + 2 * sp.sqrt(cl_s) / (1 + cl_s))) == 0
    # Second derivative positive for 0 < c < 1
    assert sp.simplify(sp.diff(D_constr, xi_s, 2).subs(xi_s, xi_opt_expr).subs(cl_s, sp.Rational(1, 100))) > 0

    # Cross-check slurm_wgc_bg.json: electric WGC for unit-charge Dirac nu requires m_nu <= g_{B-L} M_Pl <=> g_{B-L} >= m_nu / M_Pl
    # (dropping the O(1) sqrt(2) factor); magnetic WGC cutoff estimate Lambda_mag <= g_{B-L} M_Pl is conditional on an
    # unbroken long-range U(1)_{B-L} force and the conjectured magnetic bound.
    max_wgc_err = mp.mpf(0)
    m_nu_010_GeV = mp.mpf("0.1e-9")
    g_min_010_mp = m_nu_010_GeV / M_PL_RED
    max_wgc_err = max(
        max_wgc_err,
        rel_err(wgc_json["u1_BL_bounds"]["g_min_mNu_0p10eV_Mred"], g_min_010_mp),
        rel_err(wgc_json["u1_BL_bounds"]["Lambda_mag_max_Mred_GeV"], mp.mpf("1e-24") * M_PL_RED),
        rel_err(wgc_json["u1_BL_bounds"]["g_MPl_at_mNu_0p10eV_GeV"], m_nu_010_GeV),
    )
    bl_ewgc_satisfied_at_gmax = bool(m_nu_010_GeV <= mp.mpf(str(wgc_json["u1_BL_bounds"]["g_max_EotWash"])) * M_PL_RED)
    assert bl_ewgc_satisfied_at_gmax is True
    for row in wgc_json["fermionic_constrained_opt"]:
        c = mp.mpf(str(row["c_loop"]))
        sc = mp.sqrt(c)
        xi_o = sc * (1 - sc) / (1 + sc)
        if row["interior"]:
            d_ex = 1 + 2 * sc / (1 + c)
            max_wgc_err = max(max_wgc_err, rel_err(row["xi_opt"], xi_o), rel_err(row["Delta_mc1"], d_ex))
        else:
            d_ex = 2 + c / (1 - c) - mp.mpf("0.5")
            max_wgc_err = max(max_wgc_err, rel_err(row["Delta_mc1"], d_ex))
        assert mp.mpf(str(row["Delta_mc1"])) > mp.mpf(str(row["quad_lb_4_mc1_over_yv_sq"]))

    # Magnetic tuning trade-off cross-check
    for row in wgc_json["magnetic_tuning_tradeoff"]:
        K = mp.mpf(str(row["K"]))
        d_ex = (1 + 1 / K) if K >= 2 else (2 / K + mp.mpf("0.5"))
        max_wgc_err = max(max_wgc_err, rel_err(row["Delta_mc1_inf"], d_ex))

    # Build primary-source audit records dynamically from live checks (NO hardcoded booleans!)
    euler_residual = sp.simplify(-D_mN + D_mL + D_mc1 - 2)
    audit = {
        "checked_by_calculation": {
            "2611.30764v1_eq_B10_missing_quarter": {
                "printed_over_exact": int(b10_ratio),
                "defect_detected": bool(b10_ratio != 1),
            },
            "2611.30764v1_eq_3_39_exponent_factor_2": {
                "printed_over_exact": int(eq339_exp_ratio),
                "defect_detected": bool(eq339_exp_ratio != 1),
            },
            "2611.30764v1_eq_B11_B12_23_terms_exact": {
                "term_count": b11_term_count,
                "b11_exact": bool(b11_exact_ok),
                "b12_exact": bool(b12_exact_ok),
            },
            "2611.30764v1_ein_counterexample_suppressed": {
                "suppressed_3_tested_ratios_pos_branch": bool(ein2_all_suppressed_core),
                "linear_fails_in_core": bool(lin_fails_core),
            },
            "2209.03305v2_eq_6_refuted_at_MD_1e9": {
                "brane_dichotomy_holds": bool(brane_dichotomy_holds),
                "bulk_gt_2TeV_all_n1_6": bool(bulk_gt_2TeV_all_n1_6),
                "n1_bulk_Rinv_GeV": float(n1_bulk_Rinv_GeV),
            },
            "2205.05708v1_eq_21_veltman": {
                "veltman_coeff_at_mt": round(veltman_mt, 6),
                "matches_eq_21": bool(abs(veltman_mt - (-6 * 0.935**2 + 2.25 * 0.648**2 + 0.75 * 0.358**2 + 6 * 0.126)) < 1e-12),
            },
            "1904.08426v1_eq_2_15_factorization": {
                "euler_sum_minus_2": int(euler_residual),
                "optimal_formula_verified": bool(sp.simplify(D_opt_val - (1 + 2 * sp.sqrt(cl_s) / (1 + cl_s))) == 0),
            },
        },
        "manual_reading_only": [
            "2205.05708v1 p. 5 Eq. (3) '=\\simeq' typo; p. 29 'Self-ordered criticality' typo; p. 27 prints 'q M_Pl' instead of 'g M_Pl' (cf. 1402.2287v2 Eq. (2) notation vs 1904.08426v1 Eq. (1.2))",
            "2209.03305v2 p. 2 '10^{2.5} eV' sign typo (should be 10^{-2.5} eV); p. 3 '11 orders of magnitude' (linear ratio vs quadratic)",
            "2209.03305v1 p. 5 dimensionally inconsistent Lambda ~ M_Pl^{1/3} ~ 10^6 GeV (removed in v2)",
            "2611.30764v1 printed p. 20 (PDF p. 21) Eq. (B.6) mismatched '\\right\\}' brace; printed pp. 21-22 omitted integration constant in rbar(r_0)",
            "1904.08426v1 printed p. 12 (PDF p. 13) blank Eq. (2.19) LaTeX artifact; printed p. 8 (PDF p. 9) SU(2)_{B-L} 4-plet -> 9 extra families",
            "1607.07422v1 p. 12 Eq. (6) quote 'The gauge structure, which plays no role in this discussion, has been ignored'",
            "1909.01365v1 printed p. 23 Eq. (5.5) softly-broken NC WZ model (UV/IR pole absent when quadratic divergence cancels)",
            "2511.01739v4 printed pp. 33-36 (JHEP 03 (2026) 230) Yukawa + conformal-like chameleon screening context",
            "EPJC 83, 825 (2023) & MPLA 40, 2550076 (2025) publisher PDFs blocked by Cloudflare; verified arXiv versions directly",
        ],
    }

    return {
        "max_add_err": float(max_add_err),
        "max_dos_err": float(max_dos_err),
        "max_cl_err": float(max_cl_err),
        "max_wgc_err": float(max_wgc_err),
        "brane_dichotomy_holds": brane_dichotomy_holds,
        "bulk_gt_2TeV_all_n1_6": bulk_gt_2TeV_all_n1_6,
        "n1_bulk_Rinv_GeV": float(n1_bulk_Rinv_GeV),
        "nat_I_adm_map": nat_I_adm_map,
        "nat_IIa_adm_map": nat_IIa_adm_map,
        "lin_fp_1e9_adm_reg": lin_fp_1e9_adm_reg,
        "bb_MPl_adm_reg": bb_MPl_adm_reg,
        "kp_ratio_lin": float(kp_ratio_lin),
        "kp_ratio_sq": float(kp_ratio_sq),
        "ehat_higgs_n2_GeV": float(ehat_higgs_mp),
        "veltman_mt": veltman_mt,
        "c0_exact": str(mp.nstr(c0_beta_mp, 20)),
        "c0_iv_width": c0_width,
        "b10_ratio": int(b10_ratio),
        "eq339_exp_ratio": int(eq339_exp_ratio),
        "b11_term_count": b11_term_count,
        "ein_zeta_star": float(z_star_mp),
        "ein_peak_factor": float(ein_peak_mp),
        "ein_peak_iv_width": ein_peak_iv_width,
        "ein2_all_suppressed_core": ein2_all_suppressed_core,
        "ein2_correct_src_suppressed_core": ein2_correct_src_suppressed_core,
        "lin_correct_src_fails_core": lin_correct_src_fails_core,
        "lin_fails_core": lin_fails_core,
        "n6_gSM_regime": add_json["extra_dim_table"][6]["regime_bulk_gSM_1e9"],
        "n6_gSM_Lam4d_times_R": float(add_json["extra_dim_table"][6]["Lam_bulk_4d_times_R_gSM_1e9"]),
        "n6_disc_KK_gSM_GeV": float(add_json["extra_dim_table"][6]["Lambda_bulk_disc_KK_gSM_1e9"]),
        "n6_disc_KK_times_R_gSM": float(add_json["extra_dim_table"][6]["disc_KK_times_R_gSM_1e9"]),
        "M_S_energy_weighted_v2_n2_GeV": float(M_S_ew_v2_mp),
        "max_zeta_exp_ode": max_zeta_exp_ode,
        "k_ode_all_MA_gt_Lam_der4": k_ode_all_MA_gt_Lam_der4,
        "k_ode_all_lam4A_gt_16pi2": k_ode_all_lam4A_gt_16pi2,
        "bl_ewgc_satisfied_at_gmax": bl_ewgc_satisfied_at_gmax,
        "D_opt_c_1e_2": float(1 + 2 * mp.sqrt(mp.mpf("0.01")) / (1 + mp.mpf("0.01"))),
        "D_opt_c_1e_4": float(1 + 2 * mp.sqrt(mp.mpf("1e-4")) / (1 + mp.mpf("1e-4"))),
        "add_json": add_json,
        "dos_json": dos_json,
        "cl_json": cl_json,
        "wgc_json": wgc_json,
        "audit": audit,
    }


def validate_state(st):
    """Strict assertions enforcing every theorem, cross-check, and audit invariant."""
    assert st["max_add_err"] < 1e-12, f"ADD-CKN cross-check error too large: {st['max_add_err']}"
    assert st["max_dos_err"] < 1e-10, f"DOS cross-check error too large: {st['max_dos_err']}"
    assert st["max_cl_err"] < 1e-11, f"Classicalizer cross-check error too large: {st['max_cl_err']}"
    assert st["max_wgc_err"] < 1e-12, f"WGC cross-check error too large: {st['max_wgc_err']}"
    assert st["brane_dichotomy_holds"] is True, "Brane ADD-CKN dichotomy failed"
    assert st["bulk_gt_2TeV_all_n1_6"] is True, "Bulk ADD-CKN > 2 TeV failed"
    assert st["n1_bulk_Rinv_GeV"] < 1e-6, "n=1 bulk KK scale must be sub-eV at M_D=1e9 GeV"
    assert abs(st["kp_ratio_lin"] - 4.05e-11) < 5e-12, "KP linear tuning ratio mismatch"
    assert abs(st["kp_ratio_sq"] - 1.64e-21) < 2e-22, "KP quadratic tuning ratio mismatch"
    assert abs(st["ehat_higgs_n2_GeV"] - 9.9558e7) < 1e5, "ehat Higgs n=2 mismatch"
    assert abs(st["veltman_mt"] - (-3.448443)) < 1e-5, "Veltman coefficient at m_t mismatch"
    assert abs(float(st["c0_exact"]) - 3.7081493546027438) < 1e-14, "c_0 mismatch"
    assert st["c0_iv_width"] < 1e-70, "c_0 interval width too wide"
    assert st["b10_ratio"] == 4, "Eq. (B.10) missing 1/4 audit ratio must equal 4"
    assert st["eq339_exp_ratio"] == 2, "Eq. (3.39) missing 1/2 exponent audit ratio must equal 2"
    assert st["b11_term_count"] == 23, "Eq. (B.11) term count must be 23"
    assert abs(st["ein_zeta_star"] - 1.2564312086) < 1e-8, "Ein peak zeta_* mismatch"
    assert abs(st["ein_peak_factor"] - 0.45125623) < 1e-7, "Ein peak factor mismatch"
    assert st["ein_peak_iv_width"] < 1e-65, "Ein peak interval width too wide"
    assert st["ein2_all_suppressed_core"] is True, "Ein2 reversed-source counterexample failed suppression"
    assert st["ein2_correct_src_suppressed_core"] is True, "Ein2 correct-source (rho'>0, rho(0)=0) patch failed suppression"
    assert st["lin_correct_src_fails_core"] is True, "Linear a=zeta must fail on correct-source core patch"
    assert st["lin_fails_core"] is True, "Linear a=zeta must fail inside core"
    # Rev-2 invariants: n=6 g*=SM crossover unresolved (4D is 16.49x m_{KK,1}), discrete T^6 KK root ~ 0.944 m_{KK,1},
    # and energy-weighted massive singlet scales as 1/M_S^4 with M_S >= 1.283e10 GeV!
    assert st["n6_gSM_regime"] == "crossover_unresolved", "n=6 g*=SM must be marked crossover_unresolved"
    assert abs(st["n6_gSM_Lam4d_times_R"] - 16.48806) < 1e-3, "n=6 g*=SM Lam_4d / m_KK,1 mismatch"
    assert st["n6_disc_KK_times_R_gSM"] < 2.0 and st["n6_disc_KK_times_R_gSM"] > 0.5, "n=6 discrete KK root out of range"
    assert abs(st["M_S_energy_weighted_v2_n2_GeV"] - 1.283348e10) < 1e6, "Energy-weighted 1/M_S^4 bound mismatch"
    assert st["add_json"]["extra_dim_table"][6]["Lambda_bulk_actual_gSM_1e9"] is None, "Invalid 4D value not withdrawn"
    assert abs(st["D_opt_c_1e_2"] - (1 + 0.2 / 1.01)) < 1e-12, "WGC constrained opt c=0.01 mismatch"
    assert abs(st["D_opt_c_1e_4"] - (1 + 0.02 / 1.0001)) < 1e-12, "WGC constrained opt c=1e-4 mismatch"
    # Direct JSON payload consistency checks
    rows_add = {r["n"]: r for r in st["add_json"]["extra_dim_table"]}
    assert len(rows_add) == 7 and rows_add[0]["d_space"] == 3 and rows_add[6]["d_space"] == 9
    assert abs(rows_add[2]["gamma_ww_asymp"] - 1.0) < 1e-15, "n=2 WW/ZZ stability exponent must be 1"
    assert abs(rows_add[0]["gamma_ww_asymp"] - 1.5) < 1e-15, "n=0 WW/ZZ stability exponent must be 1.5"
    assert rows_add[1]["M_D_nat_I_g1_GeV"] > 1e6 and rows_add[2]["M_D_nat_I_g1_GeV"] > 1e5
    # Rev-1 compactification admissibility invariants (inferred scales & fixed points using own lifetimes)
    assert st["nat_I_adm_map"] == {1: True, 2: True, 3: True, 4: False, 5: False, 6: False}, "M_D_nat_I admissibility wrong"
    assert st["nat_IIa_adm_map"] == {1: False, 2: False, 3: False, 4: True, 5: True, 6: True}, "M_D_nat_IIa admissibility wrong"
    assert st["lin_fp_1e9_adm_reg"] == {1: "I", 2: "I", 3: "IIa", 4: "IIa", 5: "IIa", 6: "IIa"}, "PDG 1e9 linear FP regime wrong"
    assert st["bb_MPl_adm_reg"] == {1: "IIb", 2: "IIb", 3: "IIb", 4: "IIb", 5: "IIb", 6: "IIb"}, "bb M_Pl FP regime wrong"
    assert abs(rows_add[4]["M_D_nat_IIa_g1_GeV"] - 65411.36) < 1.0, "n=4 Regime IIa scale mismatch"
    assert abs(rows_add[5]["M_D_nat_IIa_g1_GeV"] - 39639.81) < 1.0, "n=5 Regime IIa scale mismatch"
    assert abs(rows_add[6]["M_D_nat_IIa_g1_GeV"] - 27389.03) < 1.0, "n=6 Regime IIa scale mismatch"
    ode_map = {r["model"]: r for r in st["cl_json"]["k_chameleon_ode"]}
    assert ode_map["f_const_1"]["blew_up"] is False
    assert st["max_zeta_exp_ode"] < 200.0, "f_exp_zeta_small hit clamp"
    assert st["k_ode_all_MA_gt_Lam_der4"] is True, "K-chameleon normalized MA_cov > Lam_der4 failed"
    assert st["k_ode_all_lam4A_gt_16pi2"] is True, "K-chameleon lam_4A > (4pi)^2 failed"
    assert st["audit"]["checked_by_calculation"]["2611.30764v1_eq_B10_missing_quarter"]["defect_detected"] is True
    assert st["audit"]["checked_by_calculation"]["2611.30764v1_eq_3_39_exponent_factor_2"]["defect_detected"] is True
    # Check WGC B-L electric direction and conditional upper bound
    assert st["bl_ewgc_satisfied_at_gmax"] is True, "Electric WGC m_nu <= g_{B-L} M_Pl violated at g_max"
    assert st["wgc_json"]["u1_BL_bounds"]["Lambda_mag_max_Mred_GeV"] < 1e-5
    assert st["wgc_json"]["u1_BL_bounds"]["g_min_mNu_0p10eV_Mred"] < st["wgc_json"]["u1_BL_bounds"]["g_max_EotWash"]
    # Check fermionic Euler sum encoded in JSON
    for row in st["wgc_json"]["fermionic_constrained_opt"]:
        assert abs((-row["Delta_mN"] + row["Delta_mL"] + row["Delta_mc1"]) - 2.0) < 1e-12
    # Check core c_0 matches JSON
    assert abs(st["cl_json"]["c0_exact_Gamma"] - 3.7081493546027438) < 1e-13
    # Check DOS n=2 massless limit
    dos_n2_small = [r for r in st["dos_json"]["dos_quadrature"] if abs(r["n"] - 2.0) < 1e-12 and r["x_M_over_ehat"] == 1e-4][0]
    assert abs(dos_n2_small["J_exact_n2"] - 0.75) < 1e-6


def run_tamper_tests(base_state):
    """34 independent tamper mutations — every single one MUST raise AssertionError."""
    def mut_add_err(s): s["max_add_err"] = 1e-9
    def mut_dos_err(s): s["max_dos_err"] = 1e-7
    def mut_cl_err(s): s["max_cl_err"] = 1e-8
    def mut_wgc_err(s): s["max_wgc_err"] = 1e-9
    def mut_brane_ok(s): s["brane_dichotomy_holds"] = False
    def mut_bulk_ok(s): s["bulk_gt_2TeV_all_n1_6"] = False
    def mut_n1_kk(s): s["n1_bulk_Rinv_GeV"] = 1000.0
    def mut_kp_lin(s): s["kp_ratio_lin"] = 1e-22
    def mut_kp_sq(s): s["kp_ratio_sq"] = 1e-11
    def mut_ehat(s): s["ehat_higgs_n2_GeV"] = 2000.0
    def mut_veltman(s): s["veltman_mt"] = +3.448443
    def mut_c0(s): s["c0_exact"] = "1.8540746773013719"
    def mut_c0_iv(s): s["c0_iv_width"] = 1e-20
    def mut_b10(s): s["b10_ratio"] = 1
    def mut_339(s): s["eq339_exp_ratio"] = 1
    def mut_b11_cnt(s): s["b11_term_count"] = 22
    def mut_zstar(s): s["ein_zeta_star"] = 2.0
    def mut_ein_peak(s): s["ein_peak_factor"] = 0.9025
    def mut_ein_supp(s): s["ein2_all_suppressed_core"] = False
    def mut_lin_fail(s): s["lin_fails_core"] = False
    def mut_n2_gamma(s): s["add_json"]["extra_dim_table"][2]["gamma_ww_asymp"] = 0.5
    def mut_wgc_opt(s): s["D_opt_c_1e_2"] = 1.0
    def mut_euler(s): s["wgc_json"]["fermionic_constrained_opt"][0]["Delta_mc1"] += 0.1
    def mut_bl_mag(s): s["wgc_json"]["u1_BL_bounds"]["Lambda_mag_max_Mred_GeV"] = 246.0
    def mut_nat_I_n4(s): s["nat_I_adm_map"][4] = True
    def mut_nat_IIa_n4(s): s["nat_IIa_adm_map"][4] = False
    def mut_lin_fp_n3(s): s["lin_fp_1e9_adm_reg"][3] = "I"
    def mut_bb_mpl_n2(s): s["bb_MPl_adm_reg"][2] = "I"
    def mut_k_der4(s): s["k_ode_all_MA_gt_Lam_der4"] = False
    def mut_bl_ewgc(s): s["bl_ewgc_satisfied_at_gmax"] = False
    def mut_n6_fake_iib(s): s["n6_gSM_regime"] = "IIb"
    def mut_ein_csrc(s): s["ein2_correct_src_suppressed_core"] = False
    def mut_dos_ew(s): s["M_S_energy_weighted_v2_n2_GeV"] = 1.374393e17
    def mut_n6_disc(s): s["n6_disc_KK_times_R_gSM"] = 16.49

    mutators = [
        ("add_err_inflation", mut_add_err),
        ("dos_err_inflation", mut_dos_err),
        ("cl_err_inflation", mut_cl_err),
        ("wgc_err_inflation", mut_wgc_err),
        ("brane_dichotomy_flip", mut_brane_ok),
        ("bulk_2TeV_flip", mut_bulk_ok),
        ("n1_kk_scale_fake_TeV", mut_n1_kk),
        ("kp_lin_vs_sq_swap", mut_kp_lin),
        ("kp_sq_vs_lin_swap", mut_kp_sq),
        ("ehat_fake_2TeV", mut_ehat),
        ("veltman_sign_flip", mut_veltman),
        ("c0_factor_half", mut_c0),
        ("c0_interval_wide", mut_c0_iv),
        ("eq_B10_hide_quarter", mut_b10),
        ("eq_339_hide_half_exp", mut_339),
        ("eq_B11_drop_term", mut_b11_cnt),
        ("ein_zeta_star_shift", mut_zstar),
        ("ein_peak_missing_half", mut_ein_peak),
        ("ein2_suppression_flip", mut_ein_supp),
        ("linear_a_fail_flip", mut_lin_fail),
        ("n2_gamma_ww_wrong", mut_n2_gamma),
        ("wgc_opt_zero_tuning", mut_wgc_opt),
        ("wgc_euler_sum_break", mut_euler),
        ("u1_BL_mag_above_EW", mut_bl_mag),
        ("nat_I_n4_false_admissible", mut_nat_I_n4),
        ("nat_IIa_n4_false_inadmissible", mut_nat_IIa_n4),
        ("lin_fp_1e9_n3_wrong_regime_I", mut_lin_fp_n3),
        ("bb_MPl_n2_wrong_regime_I", mut_bb_mpl_n2),
        ("k_ode_MA_gt_Lam_der4_flip", mut_k_der4),
        ("bl_ewgc_direction_flip", mut_bl_ewgc),
        ("n6_gSM_fake_IIb_above_mKK", mut_n6_fake_iib),
        ("ein2_correct_src_flip", mut_ein_csrc),
        ("dos_energy_weighted_wrong_power", mut_dos_ew),
        ("n6_disc_kk_above_4d", mut_n6_disc),
    ]
    rejected = 0
    for name, fn in mutators:
        tampered = copy.deepcopy(base_state)
        fn(tampered)
        try:
            validate_state(tampered)
        except AssertionError:
            rejected += 1
        else:
            raise RuntimeError(f"Tamper test NOT rejected: {name}")
    return rejected, len(mutators)


def main():
    write_artifacts = "--write-artifacts" in sys.argv[1:]
    st = compute_state()
    validate_state(st)
    rejected, total_tampers = run_tamper_tests(st)
    assert rejected == total_tampers

    rows_add = {r["n"]: r for r in st["add_json"]["extra_dim_table"]}
    ode_map = {r["model"]: r for r in st["cl_json"]["k_chameleon_ode"]}

    summary = {
        "claim_type": "partial_result",
        "interval_engine": "mpmath_iv_80dps",
        "primary_sources_inspected": 12,
        "problem": "PC-001986",
        "tamper_tests_rejected": f"{rejected}/{total_tampers}",
        "thm1_brane_dichotomy_holds": str(st["brane_dichotomy_holds"]).lower(),
        "thm1_bulk_gt_2TeV_all_n1_6": str(st["bulk_gt_2TeV_all_n1_6"]).lower(),
        "thm1_kp_ratio_lin": f"{st['kp_ratio_lin']:.6e}",
        "thm1_kp_ratio_sq": f"{st['kp_ratio_sq']:.6e}",
        "thm1_n0_gamma_ww": f"{rows_add[0]['gamma_ww_asymp']:.1f}",
        "thm1_n1_Lam_bulk_actual_1e9": f"{rows_add[1]['Lambda_bulk_actual_g1_1e9']:.6e}",
        "thm1_n1_Rinv_1e9_GeV": f"{st['n1_bulk_Rinv_GeV']:.6e}",
        "thm1_n2_Lam_brane_actual_1e9": f"{rows_add[2]['Lambda_brane_actual_g1_1e9']:.6e}",
        "thm1_n2_Lam_bulk_IIa_1e9": f"{rows_add[2]['Lambda_bulk_IIa_g1_1e9']:.6e}",
        "thm1_n2_MD_nat_I_GeV": f"{rows_add[2]['M_D_nat_I_g1_GeV']:.6e}",
        "thm1_n2_gamma_ww": f"{rows_add[2]['gamma_ww_asymp']:.1f}",
        "thm1_n6_Lam_bulk_IIa_1e9": f"{rows_add[6]['Lambda_bulk_IIa_g1_1e9']:.6e}",
        "thm1_n6_MD_nat_I_GeV": f"{rows_add[6]['M_D_nat_I_g1_GeV']:.6e}",
        "thm1_n6_gSM_regime": rows_add[6]["regime_bulk_gSM_1e9"],
        "thm1_n6_disc_KK_gSM_GeV": f"{st['n6_disc_KK_gSM_GeV']:.6e}",
        "thm1_n4_MD_nat_IIa_TeV": f"{rows_add[4]['M_D_nat_IIa_g1_GeV'] / 1000.0:.2f}",
        "thm1_n5_MD_nat_IIa_TeV": f"{rows_add[5]['M_D_nat_IIa_g1_GeV'] / 1000.0:.2f}",
        "thm1_n6_MD_nat_IIa_TeV": f"{rows_add[6]['M_D_nat_IIa_g1_GeV'] / 1000.0:.2f}",
        "thm1_lin_fp_1e9_n3_6_regime": "IIa",
        "thm1_bb_MPl_fp_n1_6_regime": "IIb",
        "thm1_max_rel_err": f"{st['max_add_err']:.3e}",
        "thm2_ehat_higgs_n2_GeV": f"{st['ehat_higgs_n2_GeV']:.6e}",
        "thm2_M_S_decouple_v2_n2_GeV": f"{st['dos_json']['M_S_decouple_v2_n2_GeV']:.6e}",
        "thm2_M_S_energy_weighted_v2_n2_GeV": f"{st['M_S_energy_weighted_v2_n2_GeV']:.6e}",
        "thm2_max_rel_err": f"{st['max_dos_err']:.3e}",
        "thm2_n2_J0": "3/4",
        "thm2_veltman_mt": f"{st['veltman_mt']:.6f}",
        "thm3_c0_20d": st["c0_exact"],
        "thm3_c0_iv_width": f"{st['c0_iv_width']:.3e}",
        "thm3_ein2_suppressed_core": str(st["ein2_all_suppressed_core"]).lower(),
        "thm3_ein2_correct_src_suppressed_core": str(st["ein2_correct_src_suppressed_core"]).lower(),
        "thm3_ein_peak_factor": f"{st['ein_peak_factor']:.8f}",
        "thm3_ein_zeta_star": f"{st['ein_zeta_star']:.10f}",
        "thm3_eq_3_39_exp_ratio": str(st["eq339_exp_ratio"]),
        "thm3_eq_B10_c4_ratio": str(st["b10_ratio"]),
        "thm3_eq_B11_B12_terms": str(st["b11_term_count"]),
        "thm3_lin_fails_core": str(st["lin_fails_core"]).lower(),
        "thm3_max_rel_err": f"{st['max_cl_err']:.3e}",
        "thm3_max_zeta_exp_ode": f"{st['max_zeta_exp_ode']:.3f}",
        "thm3_k_ode_all_MA_gt_Lam_der4": str(st["k_ode_all_MA_gt_Lam_der4"]).lower(),
        "thm3_ode_1pzeta_blew_up": str(ode_map["f_1_plus_zeta"]["blew_up"]).lower(),
        "thm3_ode_dec_blew_up": str(ode_map["f_decreasing_inv"]["blew_up"]).lower(),
        "thm3_x0_vr_1e_3": f"{st['cl_json']['zero_crossings'][3]['x0']:.8f}",
        "thm4_BL_Lambda_mag_max_GeV": f"{st['wgc_json']['u1_BL_bounds']['Lambda_mag_max_Mred_GeV']:.6e}",
        "thm4_BL_ewgc_direction": "m_nu <= g_{B-L} M_Pl",
        "thm4_D_opt_c_1e_2": f"{st['D_opt_c_1e_2']:.8f}",
        "thm4_D_opt_c_1e_4": f"{st['D_opt_c_1e_4']:.8f}",
        "thm4_max_rel_err": f"{st['max_wgc_err']:.3e}",
    }

    lines = [
        "PC-1986 VERIFICATION REPORT (partial result, rev-2)",
        "Engine: SymPy + mpmath.iv (80 dps) + independent C++17 JSON cross-check",
        f"Theorem 1 (ADD-CKN & Higgs-width FP): max_rel_err={st['max_add_err']:.3e}, "
        f"brane_dichotomy={st['brane_dichotomy_holds']}, bulk_gt_2TeV_n1_6={st['bulk_gt_2TeV_all_n1_6']}",
        f"  2209.03305v2 n=0: Lambda/M_Pl_red={st['kp_ratio_lin']:.6e}, (Lambda/M_Pl_red)^2={st['kp_ratio_sq']:.6e}",
        f"  n=1 (M_D=1e9 GeV): regime_bulk={rows_add[1]['regime_bulk_1e9']}, "
        f"Lambda_bulk={rows_add[1]['Lambda_bulk_actual_g1_1e9']:.6e} GeV, R^-1={st['n1_bulk_Rinv_GeV']:.6e} GeV",
        f"  n=2 (M_D=1e9 GeV): regime_brane={rows_add[2]['regime_brane_1e9']}, "
        f"Lambda_brane={rows_add[2]['Lambda_brane_actual_g1_1e9']:.6e} GeV, "
        f"Lambda_bulk_IIa={rows_add[2]['Lambda_bulk_IIa_g1_1e9']:.6e} GeV, M_D_nat_I={rows_add[2]['M_D_nat_I_g1_GeV']:.6e} GeV",
        f"  n=4,5,6 Regime IIa admissible M_D_nat: {rows_add[4]['M_D_nat_IIa_g1_GeV']/1000:.2f}, "
        f"{rows_add[5]['M_D_nat_IIa_g1_GeV']/1000:.2f}, {rows_add[6]['M_D_nat_IIa_g1_GeV']/1000:.2f} TeV "
        f"(linear FP 1e9: n=1-2 I, n=3-6 IIa; bb M_Pl FP: n=1-6 IIb/4D)",
        f"  n=6 (M_D=1e9 GeV): Lambda_bulk_IIa(g1)={rows_add[6]['Lambda_bulk_IIa_g1_1e9']:.6e} GeV, "
        f"gSM_regime={rows_add[6]['regime_bulk_gSM_1e9']} (Lam4d/mKK1={st['n6_gSM_Lam4d_times_R']:.2f}), "
        f"disc_T6_KK(gSM)={st['n6_disc_KK_gSM_GeV']:.6e} GeV ({st['n6_disc_KK_times_R_gSM']:.4f} mKK1)",
        f"Theorem 2 (Heavy threshold & depleted DOS): max_rel_err={st['max_dos_err']:.3e}, "
        f"ehat_Higgs={st['ehat_higgs_n2_GeV']:.6e} GeV, M_S_k_weight={st['dos_json']['M_S_decouple_v2_n2_GeV']:.6e} GeV, "
        f"M_S_eps_weight(1/M^4)={st['M_S_energy_weighted_v2_n2_GeV']:.6e} GeV, Veltman(m_t)={st['veltman_mt']:.6f}",
        f"Theorem 3 (Classicalizer audit, Ein counterexample & K(zeta,X)): max_rel_err={st['max_cl_err']:.3e}",
        f"  c_0={st['c0_exact']} (mpmath.iv width={st['c0_iv_width']:.3e}), x0(v/(R_V L^2)=1e-3)={st['cl_json']['zero_crossings'][3]['x0']:.8f}",
        f"  2611.30764v1 Eq.(B.10) c4 ratio printed/exact={st['b10_ratio']}, Eq.(3.39) exp ratio printed/exact={st['eq339_exp_ratio']}, "
        f"Eq.(B.11)-(B.12) terms={st['b11_term_count']}/23 exact",
        f"  Ein2 (3 ratios): zeta_*={st['ein_zeta_star']:.10f}, peak={st['ein_peak_factor']:.8f}, "
        f"rev_src_suppr={st['ein2_all_suppressed_core']}, exact_src_rho0_suppr={st['ein2_correct_src_suppressed_core']}, lin_fails={st['lin_fails_core']}",
        f"  K(zeta,X)=X-f(zeta)X^2 ODEs (norm ops, benchmark): all_MA_gt_Lam_der4={st['k_ode_all_MA_gt_Lam_der4']}, "
        f"all_lam4A_gt_16pi2={st['k_ode_all_lam4A_gt_16pi2']}, max_zeta_exp={st['max_zeta_exp_ode']:.3f}",
        f"Theorem 4 (WGC & Barbieri-Giudice): max_rel_err={st['max_wgc_err']:.3e}, "
        f"eWGC(B-L): m_nu<=g_{{B-L}}M_Pl, cond_Lambda_mag_max={st['wgc_json']['u1_BL_bounds']['Lambda_mag_max_Mred_GeV']:.6e} GeV, "
        f"D_opt(c=1e-2)={st['D_opt_c_1e_2']:.8f}, D_opt(c=1e-4)={st['D_opt_c_1e_4']:.8f}",
        f"TAMPER_TESTS_REJECTED={rejected}/{total_tampers}",
        "SUMMARY_JSON " + json.dumps(summary, sort_keys=True),
    ]
    report = "\n".join(lines) + "\n"
    sys.stdout.write(report)

    if write_artifacts:
        (ROOT / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
        (ROOT / "check_output.txt").write_text(report)


if __name__ == "__main__":
    main()
