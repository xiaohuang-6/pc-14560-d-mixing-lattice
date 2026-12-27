#!/usr/bin/env python3
"""Schema/invariant validator and 16 adversarial tamper tests for PC-014560."""
from __future__ import annotations

import copy
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def load_all(base: Path = DATA) -> dict[str, dict]:
    names = [
        "sympy_uspin_renorm.json",
        "arb_kernels_asymptotics.json",
        "coupled_kmatrix_uncertainty.json",
        "fv_and_inverse_problem.json",
        "phenom_audit.json",
        "hlt_cpp_results.json",
        "errata_ledger.json",
    ]
    return {n: json.loads((base / n).read_text()) for n in names}


def validate_bundle(bundle: dict[str, dict]) -> None:
    m1 = bundle["sympy_uspin_renorm.json"]
    assert m1["status"] == "PASS"
    assert m1["section1_hamiltonian_cp"]["cp_conserving_m2_minus_m1_exact"] == "-2*M_12r"
    assert m1["section1_hamiltonian_cp"]["cp_conserving_G2_minus_G1_exact"] == "-2*Gamma_12r"
    assert m1["section1_hamiltonian_cp"]["rephasing_invariance_verified"] is True
    assert m1["section1_hamiltonian_cp"]["kramers_kronig_signs_verified"] is True
    assert m1["section2_uspin_ckm"]["fixed_2504_eq2_41_exact_zero"] is True
    assert m1["section2_uspin_ckm"]["verify_2506_eq6_1_exact_zero"] is True
    assert m1["section2_uspin_ckm"]["split_even_identity_exact"] is True
    assert m1["section3_dirac_fierz_su4"]["su4_dim_sum"] == 256
    assert m1["section3_dirac_fierz_su4"]["M_is_involution"] is True
    assert m1["section3_dirac_fierz_su4"]["M_is_unitary"] is False
    assert m1["section3_dirac_fierz_su4"]["traceless_Qss_minus_Qdd_all_4_contractions_zero"] is True
    assert m1["section3_dirac_fierz_su4"]["trace_Qss_plus_Qdd_nonzero"] == 2
    assert m1["section3_dirac_fierz_su4"]["C_eigenvalues"]["O1_minus"] == -1
    assert m1["section3_dirac_fierz_su4"]["C_eigenvalues"]["O2_minus"] == 1
    assert m1["section4_correlator_parity"]["fv_to_iv_normalization_exact"] is True

    m2 = bundle["arb_kernels_asymptotics.json"]
    assert m2["status"] == "PASS" and m2["dps"] == 80
    assert abs(float(m2["rescaling_alphas"]["c0"]["alpha"]) - 1.0) < 1e-12
    for k in ("c0", "c1", "c2", "c3"):
        assert float(m2["hilbert_transform_checks"][k]["diff_2F1_vs_rational"]) < 1e-65
        assert float(m2["hilbert_transform_checks"][k]["diff_hilbert_integral_vs_rational"]) < 1e-18
    assert float(m2["hilbert_transform_checks"]["g"]["diff_hilbert_integral_vs_dawson"]) < 1e-14
    assert float(m2["mellin_breit_wigner_2606_28167"]["eq1_vs_eq2_diff"]) < 1e-65
    assert float(m2["mellin_breit_wigner_2606_28167"]["direct_integral_vs_eq2_diff"]) < 1e-9
    assert float(m2["mellin_principal_value_exact"]["direct_integral_vs_closed_diff"]) < 1e-9
    assert m2["small_epsilon_asymptotics"]["g"]["c1_I"].startswith("0") or abs(float(m2["small_epsilon_asymptotics"]["g"]["c1_I"])) < 1e-50
    assert abs(float(m2["small_epsilon_asymptotics"]["c0"]["c1_R_exact_minus_half_rhoprime"])) > 0.1
    assert float(m2["small_epsilon_asymptotics"]["threshold_nonanalyticity"]["verified_diff"]) < 1e-16

    m3 = bundle["coupled_kmatrix_uncertainty.json"]
    assert m3["status"] == "PASS"
    sig = m3["hadspec_1708_pole_certification"]["sigma_pole_sheet_I"]
    assert abs(sig["a_t_E_pole"] - 0.13197) < 1e-4
    f0 = m3["hadspec_1708_pole_certification"]["f0_pole_sheet_II"]
    assert f0["found"] is True and abs(f0["a_t_Re_E"] - 0.2131) < 1e-3
    assert abs(m3["phase_space_uv_audit_2504_eq5_45"]["pub_rho_uv_exponent"] - (-3.0)) < 0.02
    assert abs(m3["phase_space_uv_audit_2504_eq5_45"]["lorentz_inv_rho_uv_exponent"] - (-4.0)) < 0.02
    assert m3["non_monotonic_cases_count"] >= 10
    assert "wbar_3.1" in m3["benchmarks_wbar"] and "wbar_5.0" in m3["benchmarks_wbar"]
    assert abs(m3["illustrative_synthetic_resonance_model"]["JP_0minus_etap_subtracted"]["extrapolation_windows"]["emin_100MeV"]["rel_err_I_g_quad"]) > 0.10
    assert "model_description" in m3["illustrative_synthetic_resonance_model"]

    m4 = bundle["fv_and_inverse_problem.json"]
    assert m4["status"] == "PASS"
    b26 = m4["benchmark_2606_14349"]
    assert len(b26["rows_15"]) == 15
    assert b26["max_rel_diff_tab_rho_A_vs_B"] < 0.01
    assert b26["ni_pole_formula_vs_exact_L12_rel_diff"] < 0.01
    c25 = m4["dm_mixing_fv_envelopes"]["comparison_to_2504_line569_tentative_target"]
    assert 0.48 < c25["ratio_m_env_over_sigma"] < 0.53
    assert 11.0 < c25["L_fm_for_m_env_L_eq_3"] < 12.5
    assert c25["volume_ratio_L3"] > 6.5
    assert "2606.14349" in c25["credit"]
    ms = m4["mellin_chebyshev_cs_bounds"]["mellin_tikhonov_scan_w3p5_eps0p5"]
    assert abs(ms[-1]["rel_err_bw"]) < 0.20 and ms[-1]["noise_amp_L2_bw"] > 1e6
    assert m4["mellin_chebyshev_cs_bounds"]["cauchy_schwarz_positivity_transfer"]["pointwise_CS_verified"] is True

    m5 = bundle["phenom_audit.json"]
    assert m5["status"] == "PASS"
    t1 = m5["table1_pdg_2024_audit"]
    assert t1["total_entries"] == 31
    assert t1["delta_mismatches"] == [] and t1["highlight_mismatches"] == []
    assert any(x["name"] == "pi(1800)*" and x["true_JP"] == "0-" for x in t1["jp_mismatches"])
    assert m5["phenomenology_benchmarks"]["CKM_2506_15584_eq6_2_check"]["rel_diff"] < 1e-3
    assert m5["phenomenology_benchmarks"]["HQE_vs_experiment_gaps"]["y_exp_over_y_HQE"] > 1.0e4

    hc = bundle["hlt_cpp_results.json"]
    assert hc["status"] == "PASS" and hc["total_runs"] == 120 and len(hc["runs"]) == 120
    assert hc["correlator_C0"] > hc["correlator_C_last"] > 0.0
    # Check Gaussian eps=0.50 w=3.5 noise=1e-6 recovery precision
    hit = [r for r in hc["runs"] if r["wbar"] == 3.5 and r["eps"] == 0.5 and r["kernel"] == "I_g" and r["rel_noise"] == 1e-6]
    assert len(hit) == 1 and abs(hit[0]["bias_signed"]) < 5e-4 and hit[0]["A_over_NA"] < 1e-3

    err = bundle["errata_ledger.json"]
    assert err["count"] == len(err["entries"]) == 19
    assert err["severity_counts"] == {"major": 5, "moderate": 7, "minor": 7}
    assert all(e["literal_verified"] is True for e in err["entries"])
    assert all(e["id"] != "E18" for e in err["entries"])
    assert err["suggested_refinement_count"] == len(err["suggested_refinements"]) == 1
    assert err["suggested_refinements"][0]["id"] == "E18"
    assert err["suggested_refinements"][0]["status"] == "withdrawn_as_erratum_offered_as_suggested_refinement"
    assert err["suggested_refinements"][0]["literal_verified"] is True


def run_tamper_tests(bundle: dict[str, dict]) -> int:
    def t01(b): b["sympy_uspin_renorm.json"]["section1_hamiltonian_cp"]["cp_conserving_m2_minus_m1_exact"] = "+2*M_12r"
    def t02(b): b["sympy_uspin_renorm.json"]["section2_uspin_ckm"]["fixed_2504_eq2_41_exact_zero"] = False
    def t03(b): b["sympy_uspin_renorm.json"]["section3_dirac_fierz_su4"]["M_is_unitary"] = True
    def t04(b): b["sympy_uspin_renorm.json"]["section3_dirac_fierz_su4"]["su4_dim_sum"] = 255
    def t05(b): b["sympy_uspin_renorm.json"]["section3_dirac_fierz_su4"]["traceless_Qss_minus_Qdd_all_4_contractions_zero"] = False
    def t06(b): b["arb_kernels_asymptotics.json"]["hilbert_transform_checks"]["c1"]["diff_2F1_vs_rational"] = "1.0e-05"
    def t07(b): b["arb_kernels_asymptotics.json"]["mellin_breit_wigner_2606_28167"]["direct_integral_vs_eq2_diff"] = "1.0e-02"
    def t08(b): b["arb_kernels_asymptotics.json"]["small_epsilon_asymptotics"]["c0"]["c1_R_exact_minus_half_rhoprime"] = "0.0"
    def t09(b): b["coupled_kmatrix_uncertainty.json"]["hadspec_1708_pole_certification"]["sigma_pole_sheet_I"]["a_t_E_pole"] = 0.145
    def t10(b): b["coupled_kmatrix_uncertainty.json"]["phase_space_uv_audit_2504_eq5_45"]["pub_rho_uv_exponent"] = -4.0
    def t11(b): b["coupled_kmatrix_uncertainty.json"]["non_monotonic_cases_count"] = 0
    def t12(b): b["fv_and_inverse_problem.json"]["benchmark_2606_14349"]["max_rel_diff_tab_rho_A_vs_B"] = 0.25
    def t13(b): b["fv_and_inverse_problem.json"]["dm_mixing_fv_envelopes"]["comparison_to_2504_line569_tentative_target"]["ratio_m_env_over_sigma"] = 1.0
    def t14(b): b["phenom_audit.json"]["table1_pdg_2024_audit"]["jp_mismatches"] = []
    def t15(b): b["hlt_cpp_results.json"]["runs"][0]["bias_signed"] = 999.0; b["hlt_cpp_results.json"]["total_runs"] = 119
    def t16(b): b["errata_ledger.json"]["entries"][0]["literal_verified"] = False

    tests = [
        ("T01_hamiltonian_sign_flip", t01),
        ("T02_uspin_ckm_unitarity_fail", t02),
        ("T03_fierz_unitary_false_claim", t03),
        ("T04_su4_dim_sum_corrupt", t04),
        ("T05_penguin_trace_leak", t05),
        ("T06_arb_2f1_tolerance_breach", t06),
        ("T07_mellin_bw_mismatch", t07),
        ("T08_c0_linear_R_zeroed", t08),
        ("T09_hadspec_sigma_pole_shift", t09),
        ("T10_uv_exponent_masked", t10),
        ("T11_non_monotonicity_erased", t11),
        ("T12_2606_table_drift", t12),
        ("T13_fv_envelope_factor2_masked", t13),
        ("T14_pdg_pi1800_misfile_hidden", t14),
        ("T15_cpp_hlt_run_count_corrupt", t15),
        ("T16_errata_unverified_flag", t16),
    ]
    rejected = 0
    for name, fn in tests:
        mut = copy.deepcopy(bundle)
        fn(mut)
        try:
            validate_bundle(mut)
            raise RuntimeError(f"TAMPER FAILED TO REJECT: {name}")
        except AssertionError:
            rejected += 1
            print(f"  REJECTED {name}")
    assert rejected == 16
    print(f"TAMPER_TESTS_REJECTED={rejected}/16")
    return rejected


def main() -> None:
    bundle = load_all()
    validate_bundle(bundle)
    if "--validate-only" in sys.argv:
        print("DATA_SCHEMA_AND_INVARIANTS=PASS")
        return
    run_tamper_tests(bundle)


if __name__ == "__main__":
    main()
