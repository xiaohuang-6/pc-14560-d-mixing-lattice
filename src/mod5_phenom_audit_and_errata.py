#!/usr/bin/env python3
"""Module 5: Phenomenological benchmark checks (2611.26449 LHCb Run 3,
2506.15584 Charm Physics review, 2508.16337 QCD condensates, 2504.16189
Table 1 PDG 2024 resonances) for PC-014560.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

# Physical constants from opened sources (PDG 2024 / 2506.15584)
HBAR_GEV_S = 6.582119569e-25  # exact CODATA 2018 (GeV*s)
TAU_D0_FS = 410.3             # PDG 2024 D^0 lifetime (fs); note 2506.15584 also quotes Belle II 410.5 fs
M_D0_PUB_TABLE = 1865.0       # 2504.16189 Table 1 caption rounding


def audit_2504_table1_pdg_resonances() -> dict:
    """Every single entry from 2504.16189 Table table:pdg-resonances (reconstruction.tex L372-438).
    Format: (table_panel, name, M_pub_central, G_pub_central, Delta_pub, bold_pub, expected_JP)
    """
    entries = [
        # Left panel: labeled J^P = 0^+
        ("0+", "f_0(500)", 0.5 * (400 + 550), 0.5 * (400 + 700), -1390, False, "0+"),
        ("0+", "f_0(980)", 0.5 * (980 + 1010), 0.5 * (40 + 70), -870, False, "0+"),
        ("0+", "a_0(980)", 0.5 * (970 + 1020), 0.5 * (60 + 140), -870, False, "0+"),
        ("0+", "f_0(1370)", 0.5 * (1250 + 1440), 0.5 * (120 + 600), -520, False, "0+"),
        ("0+", "a_0(1450)", 0.5 * (1290 + 1500), 0.5 * (60 + 280), -470, False, "0+"),
        ("0+", "f_0(1500)", 0.5 * (1430 + 1530), 0.5 * (80 + 180), -385, False, "0+"),
        ("0+", "a_0(1710)*", 1713.0, 107.0, -152, True, "0+"),
        ("0+", "f_0(1710)", 0.5 * (1680 + 1820), 0.5 * (100 + 360), -115, True, "0+"),
        ("0+", "pi(1800)*", 1810.0, 215.0, -55, True, "0-"),  # MISFILED!! J^P = 0^-, NOT 0^+!
        ("0+", "a_0(1950)*", 1931.0, 270.0, 66, True, "0+"),
        ("0+", "f_0(2020)", 0.5 * (1870 + 2080), 0.5 * (240 + 480), 110, False, "0+"),
        ("0+", "f_0(2100)*", 2095.0, 287.0, 230, False, "0+"),
        ("0+", "f_0(2200)*", 2187.0, 210.0, 322, False, "0+"),
        ("0+", "f_0(2330)ddagger", 0.5 * (2312 + 2419), 0.5 * (65 + 274), 500, False, "0+"),
        ("0+", "f_0(2470)*", 2470.0, 75.0, 605, False, "0+"),
        ("0+", "K_0*(700)", 0.5 * (630 + 730), 0.5 * (520 + 680), -1185, False, "0+"),
        ("0+", "K_0*(1430)", 1431.0, 220.0, -434, False, "0+"),
        ("0+", "K_0*(1950)*", 1957.0, 170.0, 92, True, "0+"),
        ("0+", "chi_c0(1P)*", 3414.71, 10.7, 1550, False, "0+"),
        # Right panel: labeled J^P = 0^-
        ("0-", "eta'(958)*", 957.78, 0.188, -907, False, "0-"),
        ("0-", "eta(1295)*", 1294.0, 55.0, -571, False, "0-"),
        ("0-", "pi(1300)*", 1300.0, 0.5 * (200 + 600), -565, False, "0-"),
        ("0-", "eta(1405)*", 1408.7, 50.3, -456, False, "0-"),
        ("0-", "eta(1475)*", 1476.0, 96.0, -389, False, "0-"),
        ("0-", "eta(1760)*", 1751.0, 240.0, -114, True, "0-"),
        ("0-", "X(1835)*", 1827.0, 242.0, -38, True, "0-"),
        ("0-", "eta(2225)*", 2221.0, 185.0, 356, False, "0-"),
        ("0-", "K(1460)ddagger", 1482.0, 336.0, -383, False, "0-"),
        ("0-", "K(1830)ddagger", 1874.0, 168.0, 9, True, "0-"),
        ("0-", "eta_c(1S)*", 2984.1, 30.5, 1119, False, "0-"),
        ("0-", "eta_c(2S)*", 3637.7, 11.8, 1773, False, "0-"),
    ]
    jp_mismatches = []
    delta_mismatches = []
    highlight_mismatches = []
    for panel, name, M, G, D_pub, bold_pub, exp_jp in entries:
        D_exact = M - M_D0_PUB_TABLE
        if abs(D_exact - D_pub) > 1.0:
            delta_mismatches.append({"name": name, "Delta_exact": D_exact, "Delta_pub": D_pub})
        if panel != exp_jp:
            jp_mismatches.append({"name": name, "panel": panel, "true_JP": exp_jp})
        # Check caption rule: |Delta| < 280 and Gamma < 280 (where range uses central or lower bound!)
        # Note f_0(2020) has Gamma = 240-480 (central 360 > 280, not bolded); a_0(1950) has Gamma = 270(40) < 280 (bolded).
        rule = (abs(D_exact) < 280.0) and (G < 280.0)
        if rule != bold_pub:
            highlight_mismatches.append({"name": name, "rule": rule, "bold_pub": bold_pub, "Delta": D_exact, "Gamma": G})

    # Also check quadrature combination for K(1460) and K(1830) (reconstruction.tex L448):
    # K(1830) LHCb: M = 1874 +- 43 (+59, -115) -> sqrt(43^2 + 115^2) = 122.776 -> 123 (EXACT!)
    #                 G = 168 +- 90 (+280, -104) -> sqrt(90^2 + 280^2) = 294.109 -> 294 (EXACT!)
    k1830_M_err = math.sqrt(43.0**2 + 115.0**2)
    k1830_G_err = math.sqrt(90.0**2 + 280.0**2)
    assert round(k1830_M_err) == 123
    assert round(k1830_G_err) == 294

    return {
        "total_entries": len(entries),
        "jp_mismatches": jp_mismatches,
        "delta_mismatches": delta_mismatches,
        "highlight_mismatches": highlight_mismatches,
        "K1830_quadrature_M_err": round(k1830_M_err, 3),
        "K1830_quadrature_G_err": round(k1830_G_err, 3),
    }


def audit_phenomenology_benchmarks() -> dict:
    # PDG D0 width in GeV
    Gamma_D_GeV = HBAR_GEV_S / (TAU_D0_FS * 1e-15)

    # 1. HFLAV 2022 quoted in 2504.16189 Eqs. (1.1)
    x_hflav = 0.00407
    y_hflav = 0.00643
    # 2. LHCb Run 1+2+3 (arXiv:2611.26449)
    x12_lhcb = 4.2e-3
    y12_lhcb = 6.18e-3
    phiM_lhcb_mrad = 4.0
    phiG_lhcb_mrad = 19.0

    # Check 2504.16189 Eq. (1.1) vs 2611.26449 physical scales
    abs_G12_hflav_eV = y_hflav * Gamma_D_GeV * 1e9
    abs_M12_hflav_eV = 0.5 * x_hflav * Gamma_D_GeV * 1e9
    abs_G12_lhcb_eV = y12_lhcb * Gamma_D_GeV * 1e9
    abs_M12_lhcb_eV = 0.5 * x12_lhcb * Gamma_D_GeV * 1e9

    # 3. Verify 2506.15584 Eq. (6.2) CKM hierarchy factors:
    neg_ls2 = complex(-4.792e-2, -5.6914e-7)
    two_ls_lb = complex(2.758e-5, -6.129e-5)
    neg_lb2_pub = complex(1.563e-8, 1.764e-8)
    neg_lb2_check = (two_ls_lb**2) / (4.0 * neg_ls2)
    ckm_rel_err = abs(neg_lb2_check - neg_lb2_pub) / abs(neg_lb2_pub)
    assert ckm_rel_err < 1e-3

    # 4. Verify 2508.16337 Table tab:finalResults sum (in 10^-5):
    x9, x11, x12 = 0.99, 0.051, 0.24
    sum_cond = x9 + x11 + x12  # 1.281 vs printed 1.27! (0.011 difference from rounding unrounded inputs)
    # Gap vs LHCb Run 3 x_12 = 420e-5 and y_HQE = 3.6e-7 vs LHCb Run 3 y_12 = 6.18e-3!
    gap_y_hqe = y12_lhcb / 3.6e-7
    gap_x_cond = (x12_lhcb * 1e5) / 1.27

    # 5. Check 2508.16337 text: "x_D^LO = 0.37, x_D^NLO = -0.45 => sum = -0.08" (in 10^-5)
    x_lo_nlo_sum = 0.37 + (-0.45)

    return {
        "Gamma_D0_GeV": float(f"{Gamma_D_GeV:.6e}"),
        "HFLAV_2022_in_2504": {
            "x": x_hflav, "y": y_hflav,
            "abs_M12_eV": float(f"{abs_M12_hflav_eV:.6e}"),
            "abs_Gamma12_eV": float(f"{abs_G12_hflav_eV:.6e}"),
            "abs_M12_ueV": round(abs_M12_hflav_eV * 1e6, 4),
            "abs_Gamma12_ueV": round(abs_G12_hflav_eV * 1e6, 4),
        },
        "LHCb_2026_2611_26449": {
            "x12": x12_lhcb, "y12": y12_lhcb,
            "phi2_M_mrad": phiM_lhcb_mrad, "phi2_G_mrad": phiG_lhcb_mrad,
            "abs_M12_eV": float(f"{abs_M12_lhcb_eV:.6e}"),
            "abs_Gamma12_eV": float(f"{abs_G12_lhcb_eV:.6e}"),
            "abs_M12_ueV": round(abs_M12_lhcb_eV * 1e6, 4),
            "abs_Gamma12_ueV": round(abs_G12_lhcb_eV * 1e6, 4),
            "Delta_Gamma_D_ueV": round(2.0 * abs_G12_lhcb_eV * 1e6, 4),
            "Delta_m_D_ueV": round(2.0 * abs_M12_lhcb_eV * 1e6, 4),
        },
        "CKM_2506_15584_eq6_2_check": {
            "neg_lb2_pub": f"{neg_lb2_pub.real:.3e}{neg_lb2_pub.imag:+.3e}i",
            "neg_lb2_from_unitarity": f"{neg_lb2_check.real:.3e}{neg_lb2_check.imag:+.3e}i",
            "rel_diff": round(ckm_rel_err, 6),
            "ratio_U2_to_U1": round(abs(neg_ls2) / (0.5 * abs(two_ls_lb)), 1),
            "ratio_U2_to_U0": round(abs(neg_ls2) / abs(neg_lb2_pub), 1),
        },
        "HQE_vs_experiment_gaps": {
            "y_HQE_2506_15584": 3.6e-7,
            "y_exp_over_y_HQE": round(gap_y_hqe, 1),
            "x_cond_2508_16337_sum_exact": round(sum_cond, 3),
            "x_cond_2508_16337_pub": 1.27,
            "x_LO_plus_NLO_1e5": round(x_lo_nlo_sum, 3),
            "x_exp_over_x_cond": round(gap_x_cond, 1),
        },
    }


def main() -> None:
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data/phenom_audit.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    res = {
        "module": "mod5_phenom_audit_and_errata",
        "table1_pdg_2024_audit": audit_2504_table1_pdg_resonances(),
        "phenomenology_benchmarks": audit_phenomenology_benchmarks(),
        "status": "PASS",
    }
    out_path.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    print(f"MOD5_PHENOM_STATUS=PASS -> {out_path}")


if __name__ == "__main__":
    main()
