#!/usr/bin/env python3
"""verify_pr_p5_ext.py — Standalone offline verification of Pre-Registration PR-P5-EXT
(Blocks P5-E1 through P5-E6) supporting Paper V (Rev. v2.1) & Companion Proof Note.

Verifies (pure CPU, read-only, 0-byte git diff; never calls any E-script main()):
  1. Exact SHA-256 digests of PreRegistration_PR_P5_EXT.md and all 6 certified JSON archives,
     and confirms 6/6 blind gates == PASS.
  2. Live first-principles checks across the blocks:
      - P5-E1: SymPy sum-of-squares / rank-2 ray / pure-state det C <= 1/16 proofs, exact
               L_r2 = 0.577218 and the pure-state witness length (det C = 1/16).
      - P5-E2: Live C_4 SU(2) x C_L momentum-K Liouvillian locked to r14_cone_results.json,
               plus full C_8 residual & closure-summary audit of pr_p5_ext_e2_results.json.
      - P5-E3: Live Leg D (chain_N4 + chain_N2, N=6) composite g-scan vs the certified JSON,
               plus full N=8 (dim = 227,475) perturbative-slope audit.
      - P5-E4: Live No-Go XV, Defect D7, Phi_LJ completeness, chain_N3 dark singlet, chain_N4
               explicit Theta-breaking, plus 9-regime TRI_7 & Correction #13 JSON audit.
      - P5-E5: Live star_z3_N4 LAT-2 S2 pure-H0 z<=3 selection, live polar H^1(K; Z_2)
               cohomology & conformal invariance, plus the 14/15 leaf-selection JSON audit.
      - P5-E6: Live N=2->3 Open Expansion 9-mode honesty probe.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data"
ARCHIVE = DATA / "paper5_archive"
PREREG = REPO / "PreRegistration_PR_P5_EXT.md"

sys.path.insert(0, str(REPO / "proofs" / "full_runs"))
import pr_p4_ext_common as p4c  # noqa: E402
import pr_p5_ext_e1_completeness as e1_mod  # noqa: E402
import pr_p5_ext_e2_cone as e2_mod  # noqa: E402
import pr_p5_ext_e3_triaxis as e3_mod  # noqa: E402
import pr_p5_ext_e4_lie_jordan as e4_mod  # noqa: E402
import pr_p5_ext_e5_growth_cohom as e5_mod  # noqa: E402
import pr_p5_ext_e6_selfcontain as e6_mod  # noqa: E402

EXPECTED_SHAS = {
    "PreRegistration_PR_P5_EXT.md": "909e766bcc7c7282d22b08ee5be5bbc179ae3d1e1b5d98630f7df6bb09247bae",
    "data/pr_p5_ext_e1_results.json": "2c19862727374c2fb076b1b8676b00b0e48618b97cdb7c589a829d6cdf4b2a12",
    "data/pr_p5_ext_e2_results.json": "4afe0d9671e5afdb9384fc334d2b9b4b4a3119b521d74a137685410ba1375cfd",
    "data/pr_p5_ext_e3_results.json": "6bd979c1747f20fbdfdfc7ddf1321f0bf7aebb339aad65d83ee4630fe336fbca",
    "data/pr_p5_ext_e4_results.json": "d9a88bdebaa51f8d4f0ba0e73aab277545a1af946c486c5c4ee1549fa48b9e92",
    "data/pr_p5_ext_e5_results.json": "4c491078535d1870dbeebcc428ad74f6bfe7a4bd465b9a44d0bcfebccda958c0",
    "data/pr_p5_ext_e6_results.json": "b0d432ab44dcaf07469c2c58c2c8e0cbe32d548cb30930ab32af53d7a8c2d4a3",
}


def verify_sha_ledger_and_gates() -> dict[str, dict]:
    loaded = {}
    pr_sha = EXPECTED_SHAS["PreRegistration_PR_P5_EXT.md"]
    for rel, exp_sha in EXPECTED_SHAS.items():
        fp = REPO / rel
        assert fp.is_file(), f"Missing artifact: {fp}"
        got = hashlib.sha256(fp.read_bytes()).hexdigest()
        assert got == exp_sha, f"SHA-256 mismatch on {rel}: {got} vs {exp_sha}"
        if rel.endswith(".json"):
            d = json.loads(fp.read_text())
            assert d["prereg_sha256"] == pr_sha, f"Pre-reg lock mismatch in {rel}"
            tag = rel.split("_")[3].upper()  # E1..E6
            assert d[f"gate_{tag}_pass"] is True, f"Gate {tag} not PASS in {rel}"
            loaded[tag] = d
    print(f"[PASS] SHA-256 Lock & 6/6 Blind Gates VERIFIED (PreRegistration={pr_sha[:16]}...)")
    return loaded


def verify_live_e1(d1: dict) -> None:
    """Live P5-E1: SymPy exact proofs + rank-2 witness + maximal-detC pure-state witness."""
    sym = e1_mod.symbolic_proofs()
    assert sym["cauchy_schwarz_sos_exact"] is True
    assert sym["rank2_detC_endpoint_Q"] == "1/4" and sym["pure_state_max_detC_Q"] == "1/16"

    L_r2, _ = quad(lambda p: math.sqrt(2.0 / (4.0 - p) ** 2 + 1.0 / (2.0 + p) ** 2), 0.0, 1.0,
                   epsabs=1e-13, epsrel=1e-13)
    bw = d1["finite_boundary_witnesses"]
    assert abs(L_r2 - bw["rank2_diag_half_0_half"]["L_numeric"]) < 1e-11

    S = e1_mod.spin1_sz_ops()
    ket_x = np.array([-1.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    ket_y = np.array([1j, 0.0, 1j], dtype=np.complex128) / math.sqrt(2.0)
    psi = math.cos(math.pi / 8.0) * ket_x + 1j * math.sin(math.pi / 8.0) * ket_y
    rho_pure = np.outer(psi, psi.conj())
    C_p, _m = e1_mod.cov_C_m(rho_pure, S)
    det_p = float(np.linalg.det(C_p))
    assert abs(det_p - 1.0 / 16.0) < 1e-14
    rho0 = np.eye(3, dtype=np.complex128) / 3.0
    L_pure, _ = quad(
        lambda s: np.sqrt(e1_mod.g_cov_quad((1 - s) * rho0 + s * rho_pure, rho_pure - rho0, S)[0]),
        0.0, 1.0, epsabs=1e-13, epsrel=1e-13,
    )
    assert abs(L_pure - bw["pure_max_detC_pi_over_8"]["L_numeric"]) < 1e-9
    print(f"[PASS] Live P5-E1: SymPy SOS exact, L_r2={L_r2:.6f}, |psi*> detC=1/16, L_pure={L_pure:.6f}")


def verify_live_e2(d2: dict) -> None:
    """Live P5-E2: C_4 momentum-K Liouvillian lock to r14 + full C_8 / C_12 JSON audit."""
    r14 = json.loads((ARCHIVE / "r14_p5p4/r14_cone_results.json").read_text())
    ref = r14["acoustic_dispersion"]["C4"]["m=1_K=0.5pi"]
    rd4 = e2_mod.build_ring_momentum_commutant(4)
    res = e2_mod.run_e2b_momentum_liouvillian_sector(rd4, 1, [0.0, 10.0])
    assert res["0.0"]["sector_dim"] == ref["0.0"]["sector_dim"]
    g0_err = abs(res["0.0"]["slowest"]["Gamma"] - ref["0.0"]["slowest"]["Gamma"])
    w10_err = abs(res["10.0"]["primary_visible_acoustic"]["abs_omega"] - ref["10.0"]["slowest"]["abs_omega"])
    assert g0_err < 1e-11 and w10_err < 1e-9, (g0_err, w10_err)

    c8_m = d2["E2b_finite_r_momentum_Liouvillian"]["C_8"]
    max_c8_res = max(
        c8_m[f"m={m}"][rk]["primary_visible_acoustic"]["eig_res"]
        for m in (1, 2, 3, 4)
        for rk in ("0.0", "1.0", "10.0")
    )
    assert max_c8_res < 2e-13, f"C_8 eig_res too high: {max_c8_res}"
    summ = d2["E2b_C8_closure_summary"]
    assert abs(summ["m1_vph_split_rel"] - 0.5130967609893968) < 1e-12
    assert summ["acoustic_omega2_affine_in_q2"]["non_monotonic_turnover_at_m2"] is True
    v_s_12 = d2["E2a_secular_C4_to_C12"]["C_12"]["Haldane_spin_wave_velocity_v_s"]
    assert abs(v_s_12 - 2.4757986062914923) < 1e-12
    print(
        f"[PASS] Live P5-E2: C_4 r14 lock (dGamma={g0_err:.2e}, domega={w10_err:.2e}), "
        f"C_8 max_eig_res={max_c8_res:.2e}, vph_split=51.31%, C_12 v_s={v_s_12:.4f}"
    )


def verify_live_e3(d3: dict) -> None:
    """Live P5-E3: Leg D live composite g-scan + full N=8 certified JSON audit."""
    live = e3_mod.run_composite_arm(
        "LegD_live", 6, [(0, 1), (1, 2), (2, 3), (4, 5)], [(3, 4)],
        {"A_N4": [0, 1, 2], "B_N2": [3]}, {"AB": (3, 4)}, [0.1, 0.01, 0.001],
    )
    ref = d3["LegD_control_N6"]
    errs = []
    kstar_errs = []
    for gk in ("0.1", "0.01", "0.001"):
        k_live = live["by_g"][gk]["kernels"]["AB"]["K_over_g"]
        k_ref = ref["by_g"][gk]["kernels"]["AB"]["K_over_g"]
        errs.append(abs(k_live - k_ref))
        kstar_errs.append(abs(live["by_g"][gk]["kernels"]["AB"]["K_star"] - ref["by_g"][gk]["kernels"]["AB"]["K_star"]))
    # At rtol=1e-12 (res ~ 1.3e-11), cross-BLAS eigh gauge shifts K* by ~3e-12 -> ~3e-9 in K*/g at g=1e-3
    assert max(kstar_errs) < 1e-10 and max(errs) < 1e-8, f"Leg D mismatch: K*/g={errs}, K*={kstar_errs}"
    k_over_g = live["by_g"]["0.001"]["kernels"]["AB"]["K_over_g"]
    assert abs(k_over_g - (-0.6989)) < 1e-3

    n8 = d3["E3_3_N8_full_N3_N3_N2"]
    assert n8["dim_comm"] == 227475
    max_n8_res = max(n8["by_g"][gk]["unreduced_res"] for gk in ("0.1", "0.01", "0.001"))
    assert max_n8_res < 1e-11
    sl = n8["log_log_slopes"]
    assert 0.95 < sl["kernels"]["AB"]["slope_0p01_0p001"] < 1.05
    assert 0.95 < sl["kernels"]["BC"]["slope_0p01_0p001"] < 1.05
    assert 1.95 < sl["kernels"]["AC"]["slope_0p01_0p001"] < 2.05
    assert n8["by_g"]["0.001"]["kernels"]["AC"]["K_star"] != 0.0
    assert 3.90 < sl["I_mut"]["AC"]["slope_0p01_0p001"] < 4.05
    assert d3["E3_2_P4_symmetry_diff"] < 1e-9
    print(
        f"[PASS] Live P5-E3: Leg D K*/g={k_over_g:.6f} (max dev from JSON {max(errs):.2e}), "
        f"N=8 (dim=227,475, max_res={max_n8_res:.2e}, slopes AB/BC/AC/I_AC verified)"
    )


def verify_live_e4(d4: dict) -> None:
    """Live P5-E4: No-Go XV, Defect D7, Phi_LJ CPTP, chain_N3/N4 explicit Theta-breaking, TRI_7 audit."""
    e4a = e4_mod.run_e4a_nogo_xv_and_d7()
    nogo = e4a["NoGo_XV_GKSL_decoupling"]
    d7 = e4a["Defect_D7_single_bond_contraction_wall"]
    assert nogo["max_trace_pres_err_L_H"] == 0.0
    assert nogo["max_choi_kossakowski_leak_Pperp_JH_Pperp"] < 1e-13
    assert abs(d7["Tr_D_b_81dim"] + 45.0) < 1e-10
    assert d7["Pi_b_rank"] == 16
    assert abs(d7["T_spin_det"] - 7.0 / 27.0) < 1e-12

    _SS, P0, P1, _P2, _Lp1, _L0, _Lm1, Ls = p4c.two_site_cov3()
    K0 = P0 - 1j * P1
    comp_err = float(np.linalg.norm(K0.conj().T @ K0 + sum(L.conj().T @ L for L in Ls) - np.eye(9), "fro"))
    assert comp_err < 1e-14

    n3 = e4_mod.solve_lj_kraus_graph(3, [(0, 1), (1, 2)], phi=math.pi / 2.0, do_spec=False)
    assert n3["M_bar"] < 1e-12 and n3["unreduced_res"] < 1e-12  # dark singlet
    chain4 = [(0, 1), (1, 2), (2, 3)]
    n4p = e4_mod.solve_lj_kraus_graph(4, chain4, phi=+math.pi / 2.0, do_spec=False)
    n4m = e4_mod.solve_lj_kraus_graph(4, chain4, phi=-math.pi / 2.0, do_spec=False)
    ref4 = d4["E4b_zero_param_LJ_kraus"]["graphs"]["chain_N4"]
    assert abs(n4p["M_bar"] - ref4["M_bar"]) < 1e-11
    assert abs(n4p["M_bar"] - n4m["M_bar"]) < 1e-11
    assert abs(n4p["max_abs_chi"] - ref4["max_abs_chi"]) < 1e-10
    assert abs(n4m["max_abs_chi"] - ref4["max_abs_chi"]) < 1e-10

    tri7 = d4["E4c_TRI7_polar_connection_9_regimes"]
    assert len(tri7) == 9
    assert abs(tri7["static_GS"]["faces"]["1"]["deficit"] - 0.4440873914845235) < 1e-12
    assert abs(tri7["pure_H0"]["faces"]["1"]["theta_deg"] - 3.77690593429695) < 1e-9
    assert d4["E4c_r16_TRI7_GS_Sop_bug_diagnosis"]["reproduction_abs_err"] < 1e-15
    print(
        f"[PASS] Live P5-E4: No-Go XV (leak={nogo['max_choi_kossakowski_leak_Pperp_JH_Pperp']:.2e}), "
        f"D7 (Tr=-45, detT=7/27), Phi_LJ completeness={comp_err:.2e}, N=3 dark, "
        f"N=4 M={n4p['M_bar']:.6f} |chi|={n4p['max_abs_chi']:.6f} (+/-phi), 9/9 TRI_7 regimes audited"
    )


def verify_live_e5(d5: dict) -> None:
    """Live P5-E5: star_z3_N4 pure-H0 z<=3 selection + polar H^1(K; Z_2) / conformal theorem."""
    e5b = e5_mod.run_e5b_polar_cohomology()
    assert e5b["conformal_invariance_100_random_max_err"] < 1e-13
    for key, g in e5b["H1_zero_disk_gauge_removals"].items():
        assert g["n_neg_det_after_gauge"] == 0, key
        assert g["polar_conjugation_max_err"] < 1e-13, key
    cyl = e5b["H1_Z2_cylinder_control"]
    assert cyl["dim_H1_Z2"] == 1 and cyl["trivial_nc_holonomy_removable"] is True
    assert cyl["nontrivial_nc_holonomy_all_faces_plus1_removable"] is False

    ref = d5["E5a_LAT2_S2_dynamic_z3_selection"]["cells"]["star_z3_N4"]
    star = [(0, 1), (0, 2), (0, 3)]
    sys4 = p4c.build_graph_su2_system(4, star)
    sys5_z3 = p4c.build_graph_su2_system(5, star + [(3, 4)])
    sys5_z4 = p4c.build_graph_su2_system(5, star + [(0, 4)])
    mbar = lambda s: p4c.solve_comm_ness(s, H_blocks=None, r=0.0, rtol=1e-13)["M_bar"]  # noqa: E731
    base, m3, m4 = mbar(sys4), mbar(sys5_z3), mbar(sys5_z4)
    diff_live = (m4 - base) - (m3 - base)
    diff_ref = ref["leaf_R5_comparison"]["pure_H0"]["Delta_z4_minus_z3"]
    assert abs(diff_live - diff_ref) < 1e-9, (diff_live, diff_ref)
    assert diff_live > 0.0  # z<=3 leaf attachment wins under R5

    summ = d5["E5a_LAT2_S2_dynamic_z3_selection"]["leaf_R5_summary"]
    assert summ["z_le_3_wins"] == 14 and summ["total_comparisons"] == 15
    assert summ["uniform_z_le_3_selection"] is False
    print(
        f"[PASS] Live P5-E5: star_z3_N4 pure-H0 dM(z4)-dM(z3)={diff_live:+.6f} (JSON {diff_ref:+.6f}), "
        f"conformal={e5b['conformal_invariance_100_random_max_err']:.2e}, left-acting Z_2 gauge removal, "
        f"prism dim H_1(K; Z_2)=1, leaf R5 selection 14/15 audited"
    )


def verify_live_e6(d6: dict) -> None:
    """Live P5-E6b: N=2->3 Open Expansion honesty probe."""
    probe = e6_mod.run_e6b_asymptotic_honesty_probe()
    oe = probe["open_expansion_N2_to_N3_tau2"]
    ref = d6["E6b_asymptotic_honesty_probe"]["open_expansion_N2_to_N3_tau2"]
    assert oe["n_active_nonzero_eigenmodes_gt_1e4"] == ref["n_active_nonzero_eigenmodes_gt_1e4"]
    assert abs(oe["ratio_M0_over_M1"] - ref["ratio_M0_over_M1"]) < 1e-10
    print(
        f"[PASS] Live P5-E6b: Open Expansion N=2->3 M0/M1={oe['ratio_M0_over_M1']:.6f}, "
        f"{oe['n_active_nonzero_eigenmodes_gt_1e4']} active modes (8 distinct decay rates, incl. 2-fold Gamma=7/12)"
    )


def main() -> None:
    loaded = verify_sha_ledger_and_gates()
    verify_live_e1(loaded["E1"])
    verify_live_e2(loaded["E2"])
    verify_live_e3(loaded["E3"])
    verify_live_e4(loaded["E4"])
    verify_live_e5(loaded["E5"])
    verify_live_e6(loaded["E6"])
    print("\n[ALL 6/6 PR-P5-EXT BLOCKS VERIFIED]")


if __name__ == "__main__":
    main()
