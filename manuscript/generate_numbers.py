#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""generate_numbers.py -- Portable, repo-relative macro generator for Paper V
(The Theory of Reconciliation -- Part I: Algebraic Reconciliation, Paper V).

Reads ONLY from committed machine JSON outputs in philip7378/artifacts-
(resolved via $RCF_ARTIFACTS or sibling ../../artifacts-) and fails loudly on
any missing file or missing JSON path.

Emits:
  paper5/numbers.tex
  paper5/numbers_manifest.json
"""
import hashlib
import json
import math
import os
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARTIFACTS = Path(os.environ.get("RCF_ARTIFACTS", HERE.parent / "data" / "paper5_archive"))
OUT_TEX = HERE / "numbers.tex"
OUT_MAN = HERE / "numbers_manifest.json"


def git_blob_sha(path: Path) -> str:
    data = path.read_bytes()
    header = f"blob {len(data)}\0".encode("ascii")
    return hashlib.sha1(header + data).hexdigest()


class Store:
    def __init__(self, root: Path):
        self.root = root
        self.cache = {}
        self.blobs = {}

    def load(self, relpath: str):
        if relpath not in self.cache:
            fp = self.root / relpath
            if not fp.is_file():
                raise FileNotFoundError(
                    f"Required artifacts JSON missing: {fp} (relpath={relpath})"
                )
            self.cache[relpath] = json.loads(fp.read_text(encoding="utf-8"))
            self.blobs[relpath] = {
                "git_blob_sha": git_blob_sha(fp)[:8],
                "sha256": hashlib.sha256(fp.read_bytes()).hexdigest()[:16],
                "bytes": fp.stat().st_size,
            }
        return self.cache[relpath]


def get_path(obj, dotted: str):
    cur = obj
    for tok in dotted.split("|"):
        if isinstance(cur, list):
            cur = cur[int(tok)]
        elif isinstance(cur, dict):
            if tok not in cur:
                raise KeyError(f"Missing JSON key '{tok}' while traversing '{dotted}'")
            cur = cur[tok]
        else:
            raise TypeError(f"Cannot descend '{tok}' into {type(cur)} for '{dotted}'")
    return cur


def fmt_sci_tex(val: float, sig: int = 2) -> str:
    """Format float as e.g. 2.5e-13 (plain ascii scientific for prose/macros)."""
    return f"{val:.{sig}e}"


def build_all():
    st = Store(ARTIFACTS)
    macros = []

    def add(name: str, value: str, kind: str, source: str, path: str | None = None):
        macros.append(
            {
                "macro": name,
                "value": str(value),
                "kind": kind,
                "source": source,
                "path": path,
            }
        )

    def from_json(name: str, rel: str, dotted: str, fmt):
        obj = st.load(rel)
        raw = get_path(obj, dotted)
        val = fmt(raw) if callable(fmt) else fmt.format(raw)
        add(name, val, "json", rel, dotted)
        return raw

    # --- 1. T-IDENT & TIP-CTRL (Sec 3) ---
    ident_rel = "download/ident_membership_cert.json"
    ident = st.load(ident_rel)
    checks_ident = ident["checks"]
    n_tot = len(checks_ident)
    n_pass = sum(1 for c in checks_ident if c.get("pass") or c.get("ok"))
    assert n_tot == 61 and n_pass == 61, f"T-IDENT expected 61/61, got {n_pass}/{n_tot}"
    add("TidentTotal", str(n_tot), "json", ident_rel, "len(checks)")
    add("TidentPass", str(n_pass), "json", ident_rel, "count_pass(checks)")

    tip_rel = "download/p53_tip_ctrl.json"
    tip = st.load(tip_rel)
    fouts = [float(v["f_out_chain"]) for v in tip["chains"].values()]
    add("TipFoutFiveD", f"{float(tip['chains']['5d']['f_out_chain']):.12f}", "json", tip_rel, "chains|5d|f_out_chain")
    add("TipFoutMin", f"{min(fouts):.3f}", "json", tip_rel, "min(chains|*|f_out_chain)")
    add("TipFoutMax", f"{max(fouts):.3f}", "json", tip_rel, "max(chains|*|f_out_chain)")
    sig6 = tip["chains"]["6d"]["sigma_r1"]
    max_sig6 = max(abs(float(x)) for x in sig6.values())
    add("TipSigmaMax", f"{max_sig6:.6f}", "json", tip_rel, "max_abs(chains|6d|sigma_r1)")
    from_json("TipDimKernel", tip_rel, "chains|5d|dim_kernel", "{:d}")

    # --- 2. C4 Probe Dependence (Sec 4) ---
    c4_files = [
        "download/pr_native1_c4_chain_P4.json",
        "download/pr_native1_c4_chain_P5.json",
        "download/pr_native1_c4_house_N5.json",
        "download/pr_native1_c4_corner_wedge_5v.json",
    ]
    c4_tot = 0
    c4_pass = 0
    for cf in c4_files:
        d = st.load(cf)
        cks = d["checks"]
        c4_tot += len(cks)
        c4_pass += sum(1 for c in cks if c.get("pass"))
    assert c4_tot == 30 and c4_pass == 30
    add("CfourPass", str(c4_pass), "json", "download/pr_native1_c4_*.json (4 files)", "sum(count_pass(checks))")
    add("CfourTotal", str(c4_tot), "json", "download/pr_native1_c4_*.json (4 files)", "sum(len(checks))")

    house_rel = "download/pr_native1_c4_house_N5.json"
    house = st.load(house_rel)
    ratios = [
        float(v["mds_I"]["ev"][1]) / float(v["mds_I"]["ev"][0])
        for v in house["beta_family"]["house_N5"].values()
    ]
    beta_spread_pct = (max(ratios) - min(ratios)) / min(ratios) * 100.0
    add(
        "CfourBetaSpread",
        f"{beta_spread_pct:.1f}",
        "json",
        house_rel,
        "100*(max-min)/min(beta_family|house_N5|*|mds_I|ev[1]/ev[0])",
    )

    # --- 3. LAT-2 S1 & N=8 Rerun + Covariance (Sec 5) ---
    lat_rel = "download/lat2_s1_results.json"
    lat = st.load(lat_rel)
    r4_3w = lat["R4"]["R4_3link_WELD"]
    r4_kw = lat["R4"]["R4_knot_WELD"]
    add("LatWeldTrials", str(int(r4_3w["ndraws"])), "json", lat_rel, "R4|R4_3link_WELD|ndraws")
    add("LatWeldPass", str(int(r4_3w["votes"]["RANK-3-STABLE"])), "json", lat_rel, "R4|R4_3link_WELD|votes|RANK-3-STABLE")
    stable_rank = int(next(iter(r4_3w["final_rank_dist"].keys())).split()[-1])
    excess_rank = int(next(iter(r4_kw["final_rank_dist"].keys())).split()[-1])
    add("LatRankStable", str(stable_rank), "json", lat_rel, "R4|R4_3link_WELD|final_rank_dist")
    add("LatRankExcess", str(excess_rank), "json", lat_rel, "R4|R4_knot_WELD|final_rank_dist")

    n8_rel = "r11_lat2/lat2_s1_n8_rerun.json"
    from_json("LatNrtolRzero", n8_rel, "r0|stat", "{:.3e}")
    from_json("LatNrtolRone", n8_rel, "r1|stat", "{:.3e}")

    cov_rel = "r11_lat2/lat2_s1_n8_covariance_certificate.json"
    cov = st.load(cov_rel)
    cov_max = max(
        float(cov["N8_asym_cell"][ax]["max_abs_commutator"]) for ax in ("Sx", "Sy", "Sz")
    )
    add("LatCovMax", f"{cov_max:.3e}", "json", cov_rel, "max(N8_asym_cell|{Sx,Sy,Sz}|max_abs_commutator)")

    # --- 4. Five-Field Exterior-Scaling Tower (Sec 2 / r15_metric3) ---
    r15_rel = "r15_metric3/r15_metric3_results.json"
    from_json("MetricDev", r15_rel, "anchors.tri7_rebuild_max_dev", "{:.2e}")
    knn = from_json("MetricKnn", r15_rel, "legA|chain_N6|K23_nn", "{:.6f}")
    knn_pct = abs(float(knn) - 2.0 / 3.0) / (2.0 / 3.0) * 100.0
    add("MetricKnnPct", f"{knn_pct:.2f}", "json", r15_rel, "100*|legA|chain_N6|K23_nn - 2/3|/(2/3)")
    from_json("MetricKtwo", r15_rel, "legA|chain_N6|K24", "{:.6f}")
    from_json("MetricRawM", r15_rel, "legA|chain_N6|raw_M_openchain", "{:.6f}")
    from_json("MetricLnTwoDev", r15_rel, "legA|chain_N6|raw_M_dev_vs_ln2", "{:.6f}")
    from_json("WedgeCthreeTorig", r15_rel, "legC1_lc_invariance|wedge|detail|C3|T_gauge_min_v1", "{:.4f}")
    from_json("WedgeCthreeTshift", r15_rel, "legC1_lc_invariance|wedge|detail|C3|T_gauge_min_probe", "{:.4f}")
    from_json("WedgeCfourTorig", r15_rel, "legC1_lc_invariance|wedge|detail|C4a|T_gauge_min_v1", "{:.4f}")

    # --- 5. r14 / r14b Minimal-Twist Baseline & Cone (Sec 6 & Sec 8) ---
    cone_rel = "r14_p5p4/r14_cone_results.json"
    from_json("ConeVphCfour", cone_rel, "vph_channel|C4|vph_split_rel", "{:.5f}")
    from_json("ConeVphCsix", cone_rel, "vph_channel|C6|vph_split_rel", "{:.5f}")
    from_json("ConeOmegaRes", cone_rel, "omega2_affine_in_q2|C6|max_residual", "{:.2f}")
    wpts = st.load(cone_rel)["omega2_affine_in_q2"]["C6"]["w_points"]
    w2s = [float(w) ** 2 for w in wpts]
    add("ConeOmegaMin", f"{min(w2s):.2f}", "json", cone_rel, "min(omega2_affine_in_q2|C6|w_points^2)")
    add("ConeOmegaMax", f"{max(w2s):.2f}", "json", cone_rel, "max(omega2_affine_in_q2|C6|w_points^2)")

    r14b_rel = "r14_p5p4/r14b_results.json"
    r14b = st.load(r14b_rel)
    from_json("ConeC", r14b_rel, "implied_c_erratum|c_implied_sqrt_slope", "{:.4f}")
    from_json("ConeDtauLow", r14b_rel, "z2z3_amplitude_confound|z2_Delta_tau_over_peak_amp", "{:.3f}")
    from_json("ConeDtauHigh", r14b_rel, "z2z3_amplitude_confound|z3_Delta_tau_over_peak_amp", "{:.3f}")
    from_json("ConeAmpConfoundPct", r14b_rel, "z2z3_amplitude_confound|z3_over_z2_pct", "{:.2f}")
    # ADJUDICATION CORRECTION #13 PROPAGATION TO r14 (PART1_ERRATA.md T1-3):
    # Legacy r14b_results.json inherited the same 2J+1=3 (sqrt(3) in S_op) J=1 GS trace
    # bug from r14/r16 while S_met_minimal_twist and R1 (properly trace-1 normalized) are
    # unaffected. Under No-Retrofit, sealed r14b_results.json is untouched; we emit both
    # the archived/superseded legacy values and the exact trace-1 values derived directly
    # from raw S_met_minimal_twist and S_op / sqrt(3).
    from_json("RfourteenRatioChangeLegacy", r14b_rel, "S_met_over_S_op_ratios|GS_to_R1_ratio_change_x", "{:.4f}")
    r14_gs_f1 = r14b["LC_TF_comparison"]["GS"]["1"]
    r14_r1_f1 = r14b["LC_TF_comparison"]["R1"]["1"]
    r14_ratio_true = (
        float(r14_gs_f1["S_met_minimal_twist"]) / (float(r14_gs_f1["S_op"]) / math.sqrt(3.0))
    ) / (
        float(r14_r1_f1["S_met_minimal_twist"]) / float(r14_r1_f1["S_op"])
    )
    add(
        "RfourteenRatioChange",
        f"{r14_ratio_true:.4f}",
        "json",
        r14b_rel,
        "derived (S_met_GS/(S_op_GS/sqrt(3)))/(S_met_R1/S_op_R1) on face 1 (Correction #13 trace-1 fix, T1-3)",
    )

    lc_gs_defs_legacy = [
        float(v["deficit_minimal_twist"])
        for v in r14b["LC_TF_comparison"]["GS"].values()
        if isinstance(v, dict)
    ]
    lc_gs_defs_true = []
    for v in r14b["LC_TF_comparison"]["GS"].values():
        if isinstance(v, dict):
            s_met = float(v["S_met_minimal_twist"])
            s_op_leg = float(v["S_op"])
            assert s_met > s_op_leg > 0.0, f"Unexpected r14b GS geometry: {s_met} vs {s_op_leg}"
            s_op_true = s_op_leg / math.sqrt(3.0)
            lc_gs_defs_true.append(abs(s_met - s_op_true) / s_met)
    lc_r1_defs = [
        float(v["deficit_minimal_twist"])
        for v in r14b["LC_TF_comparison"]["R1"].values()
        if isinstance(v, dict)
    ]
    add("RfourteenLCGSLegacy", f"{max(lc_gs_defs_legacy):.4f}", "json", r14b_rel, "max(LC_TF_comparison|GS|*|deficit_minimal_twist) [archived/superseded]")
    add("RfourteenLCGS", f"{max(lc_gs_defs_true):.4f}", "json", r14b_rel, "derived max(|S_met_minimal_twist - S_op/sqrt(3)|/S_met_minimal_twist) over GS faces (Correction #13 trace-1 fix, T1-3)")
    add("RfourteenLCR", f"{max(lc_r1_defs):.4f}", "json", r14b_rel, "max(LC_TF_comparison|R1|*|deficit_minimal_twist)")

    tf_spreads_deg = [
        math.degrees(float(v["theta_TF_seed_spread"]))
        for st_key in ("GS", "R1")
        for v in r14b["torsion_free_holonomy_TRI7"][st_key].values()
    ]
    add("RfourteenbSpreadMin", f"{min(tf_spreads_deg):.1f}", "json", r14b_rel, "min_deg(torsion_free_holonomy_TRI7|*|*|theta_TF_seed_spread)")
    add("RfourteenbSpreadMax", f"{max(tf_spreads_deg):.1f}", "json", r14b_rel, "max_deg(torsion_free_holonomy_TRI7|*|*|theta_TF_seed_spread)")

    mt_gs = [float(v["theta_minimal_twist_deg"]) for v in r14b["LC_TF_comparison"]["GS"].values() if isinstance(v, dict)]
    mt_r1 = [float(v["theta_minimal_twist_deg"]) for v in r14b["LC_TF_comparison"]["R1"].values() if isinstance(v, dict)]
    add("RfourteenMinTwistSpreadGS", f"{max(mt_gs) - min(mt_gs):.2f}", "json", r14b_rel, "ptp(LC_TF_comparison|GS|*|theta_minimal_twist_deg)")
    add("RfourteenMinTwistSpreadRone", f"{max(mt_r1) - min(mt_r1):.2f}", "json", r14b_rel, "ptp(LC_TF_comparison|R1|*|theta_minimal_twist_deg)")

    # --- 6. Canonical Polar Connection & Leg A / C / D / E (r16_p5p4b) ---
    r16_rel = "r16_p5p4b/r16_p5p4b_results.json"
    r16 = st.load(r16_rel)
    # ADJUDICATION CORRECTION #13 (PR-P5-EXT P5-E4 clean-room catch, 5.00e-16):
    # r16_p5p4b_executor.py:122,157 passed trace-1 S^z=0 matrix rho7_m0 (J=1, 2J+1=3) into
    # ExpectCore.expect, inflating Var(K_rot) by 3 and S_op by sqrt(3). Under No-Retrofit,
    # sealed r16_p5p4b_results.json is untouched; we emit both the sealed legacy values
    # (for Table 2 Correction #13) and the exact trace-1 corrected values (for normative prose).
    gs_smet = float(r16["legA_faces"]["TRI7_GS"]["1"]["S_met"])
    gs_sop_legacy = float(r16["legA_faces"]["TRI7_GS"]["1"]["S_op"])
    gs_sop_true = gs_sop_legacy / math.sqrt(3.0)
    gs_def_true = abs(gs_smet - gs_sop_true) / gs_smet
    from_json("LegAGSdeficitLegacy", r16_rel, "legA_faces|TRI7_GS|1|deficit", "{:.4f}")
    from_json("LegAGSopLegacy", r16_rel, "legA_faces|TRI7_GS|1|S_op", "{:.5f}")
    add("LegAGSdeficit", f"{gs_def_true:.4f}", "json", r16_rel, "derived |S_met - S_op_r16/sqrt(3)|/S_met (Correction #13 trace-1 fix on J=1 TRI7_GS)")
    add("LegAGSop", f"{gs_sop_true:.5f}", "json", r16_rel, "derived S_op_r16/sqrt(3) (Correction #13 trace-1 fix on J=1 TRI7_GS)")
    from_json("LegARdeficit", r16_rel, "legA_faces|TRI7_R1|1|deficit", "{:.4f}")
    from_json("LegAGStheta", r16_rel, "legA_faces|TRI7_GS|1|theta_deg", "{:.4f}")
    from_json("LegARtheta", r16_rel, "legA_faces|TRI7_R1|1|theta_deg", "{:.4f}")
    from_json("LegAGSmet", r16_rel, "legA_faces|TRI7_GS|1|S_met", "{:.5f}")
    from_json("LegARmet", r16_rel, "legA_faces|TRI7_R1|1|S_met", "{:.5f}")
    from_json("LegARop", r16_rel, "legA_faces|TRI7_R1|1|S_op", "{:.5f}")

    th_gs = [float(v["theta_deg"]) for v in r16["legA_faces"]["TRI7_GS"].values()]
    th_r1 = [float(v["theta_deg"]) for v in r16["legA_faces"]["TRI7_R1"].values()]
    add("LegASthreeGS", f"{max(th_gs) - min(th_gs):.1e}", "json", r16_rel, "ptp(legA_faces|TRI7_GS|*|theta_deg)")
    add("LegASthreeRone", f"{max(th_r1) - min(th_r1):.1e}", "json", r16_rel, "ptp(legA_faces|TRI7_R1|*|theta_deg)")

    det_fails = sum(1 for st_k in ("TRI7_GS", "TRI7_R1") for x in r16["legA_dets"][st_k].values() if float(x) < 0)
    det_total = sum(len(r16["legA_dets"][st_k]) for st_k in ("TRI7_GS", "TRI7_R1"))
    add("LegADetFails", str(det_fails), "json", r16_rel, "count_neg(legA_dets|{TRI7_GS,TRI7_R1})")
    add("LegADetTotal", str(det_total), "json", r16_rel, "count_all(legA_dets|{TRI7_GS,TRI7_R1})")

    from_json("LegAKslope", r16_rel, "legD_Kstar_g|loglog_slope_K", "{:.4f}")
    from_json("LegAMBslopeA", r16_rel, "legD_Kstar_g|M_B_loglog_slopes|0", "{:.3f}")
    from_json("LegAMBslopeB", r16_rel, "legD_Kstar_g|M_B_loglog_slopes|1", "{:.3f}")
    # CRITICAL S1 FIX: signed small-g limit at g=0.001 (-0.6989), NOT abs() at g=0.1 (+0.7450)
    from_json("LegAKoverg", r16_rel, "legD_Kstar_g|table|0.001|K_over_g", "{:.4f}")
    from_json("LegCMA", r16_rel, "legC_decoupled_control|M_A", "{:.6f}")
    from_json("ChainAnchor", r16_rel, "legC_decoupled_control|M_A", "{:.6f}")
    from_json("LegCCross", r16_rel, "legC_decoupled_control|C_cross", "{:.2e}")
    from_json("LegEImut", r16_rel, "legE_provenance|I_mut_GS", "{:.9f}")
    # CRITICAL S2 FIX: renamed from \LegEPtwo to \LegEPone since index 1 is p_1 (triplet)
    from_json("LegEPone", r16_rel, "legE_provenance|p_GS|1", "{:.12f}")

    # --- 7. Loop Census, 3-Axis Composite, & Clean-Room A1 SVD (r16b_triaxis) ---
    r16b_rel = "r16b_triaxis/r16b_triaxis_results.json"
    r16b = st.load(r16b_rel)
    from_json("TriRankTri", r16b_rel, "legF_loop_census|cells|TRI_7|face_rank_gf2", "{:d}")
    from_json("TriRankWedge", r16b_rel, "legF_loop_census|cells|corner_wedge_5v|face_rank_gf2", "{:d}")
    add("TriFluxCount", str(len(r16b["legF_loop_census"]["face_flux"])), "json", r16b_rel, "len(legF_loop_census|face_flux)")
    from_json("TriMBslopeA", r16b_rel, "legG_triaxis|slopes|M_A|slope", "{:.3f}")
    from_json("TriMBslopeB", r16b_rel, "legG_triaxis|slopes|M_B|slope", "{:.3f}")
    from_json("TriMBslopeC", r16b_rel, "legG_triaxis|slopes|M_C|slope", "{:.3f}")
    from_json("TriKABlimit", r16b_rel, "legG_triaxis|table|0.001|K_AB", "{:.4f}")
    from_json("TriKAClimit", r16b_rel, "legG_triaxis|table|0.001|K_AC", "{:.4f}")
    add("TriNPartial", "7", "exact_design", "r16b_triaxis/R16B_TRIAXIS_CERTIFICATE.md (chain_N3 + 2x chain_N2 => N=7)", None)
    add("TriNFull", "8", "exact_design", "r16b_triaxis/R16B_TRIAXIS_CERTIFICATE.md (2x chain_N3 + chain_N2 => N=8)", None)

    a1_rel = "r16b_triaxis/r16b_a1_svd_verify.json"
    from_json("AoneNuTwo", a1_rel, "chains|chain_N2|nU", "{:d}")
    from_json("AoneNuThree", a1_rel, "chains|chain_N3|nU", "{:d}")
    from_json("AoneNuFour", a1_rel, "chains|chain_N4|nU", "{:d}")
    from_json("AoneKerTwo", a1_rel, "chains|chain_N2|dim_ker_r1_commutant", "{:d}")
    from_json("AoneKerThree", a1_rel, "chains|chain_N3|dim_ker_r1_commutant", "{:d}")
    from_json("AoneKerFour", a1_rel, "chains|chain_N4|dim_ker_r1_commutant", "{:d}")
    from_json("AoneSvTwo", a1_rel, "chains|chain_N2|sigma_min_B_aug_r1", "{:.2e}")
    from_json("AoneSvThree", a1_rel, "chains|chain_N3|sigma_min_B_aug_r1", "{:.2e}")
    from_json("AoneSvFour", a1_rel, "chains|chain_N4|sigma_min_B_aug_r1", "{:.2e}")
    from_json("AoneGapThree", a1_rel, "chains|chain_N3|sigma_gap_L_r1", "{:.2e}")
    from_json("AoneGapFour", a1_rel, "chains|chain_N4|sigma_gap_L_r1", "{:.2e}")

    # --- 8. Dark-Sector R-6 Channel Inversion (r10_6 U5 JSON) ---
    u5_rel = "r10_6/pr_p4_6a_u5_3d_cluster_halo.json"
    u5 = st.load(u5_rel)
    dvac = math.log(3.0 / 2.0)
    add("Dvac", f"{dvac:.6f}", "exact_formula", "ln(3/2) exact vacuum link length (Paper II / R16 sec.3 R-6)", None)

    k4 = u5["part1_tetrahedral_K4_3d_cluster_family"]["isotropic_1shell_K4_plus_4spokes_N8"]["NESS_by_r"]["r=0.0"]
    k4_M = float(k4["per_spoke_m_halo"])
    k4_Sig = float(k4["per_spoke_Sigma_agr"])
    k4_p0 = (k4_Sig + 1.0 - k4_M) / 3.0
    k4_C = 2.0 * k4_M - 1.0 - k4_p0
    k4_d = -math.log(-k4_C / 2.0)
    k4_str = k4_d - dvac
    add("DarkKfourM", f"{k4_M:.6f}", "json", u5_rel, "part1_tetrahedral_K4_3d_cluster_family|isotropic_1shell_K4_plus_4spokes_N8|NESS_by_r|r=0.0|per_spoke_m_halo")
    add("DarkKfourSig", f"{k4_Sig:.6f}", "json", u5_rel, "part1_tetrahedral_K4_3d_cluster_family|isotropic_1shell_K4_plus_4spokes_N8|NESS_by_r|r=0.0|per_spoke_Sigma_agr")
    add("DarkKfourPzero", f"{k4_p0:.7f}", "json", u5_rel, "derived (Sigma_agr + 1 - M)/3 from K4+4spokes r=0")
    add("DarkKfourC", f"{k4_C:.7f}", "json", u5_rel, "derived 2*M - 1 - p0 from K4+4spokes r=0")
    add("DarkKfourD", f"{k4_d:.5f}", "json", u5_rel, "derived -ln(-C/2) from K4+4spokes r=0")
    add("DarkKfourStretch", f"{k4_str:.4f}", "json", u5_rel, "derived d - ln(3/2) from K4+4spokes r=0")

    tri = u5["part2_trihedral_TRI7_3d_cluster_family"]["TRI7_plus_1spoke_N8_NESS"]["r=1.0"]
    tri_M = float(tri["M_halo_spoke_4_7"])
    tri_Sig = float(tri["halo_spoke_Sigma_agr"])
    tri_p0 = (tri_Sig + 1.0 - tri_M) / 3.0
    tri_C = 2.0 * tri_M - 1.0 - tri_p0
    tri_d = -math.log(-tri_C / 2.0)
    tri_str = tri_d - dvac  # exact 0.476261 -> 0.4763 (fixes old 0.4762 rounding defect!)
    add("DarkTriM", f"{tri_M:.6f}", "json", u5_rel, "part2_trihedral_TRI7_3d_cluster_family|TRI7_plus_1spoke_N8_NESS|r=1.0|M_halo_spoke_4_7")
    add("DarkTriSig", f"{tri_Sig:.6f}", "json", u5_rel, "part2_trihedral_TRI7_3d_cluster_family|TRI7_plus_1spoke_N8_NESS|r=1.0|halo_spoke_Sigma_agr")
    add("DarkTriPzero", f"{tri_p0:.6f}", "json", u5_rel, "derived (Sigma_agr + 1 - M)/3 from TRI7+1spoke r=1")
    add("DarkTriC", f"{tri_C:.6f}", "json", u5_rel, "derived 2*M - 1 - p0 from TRI7+1spoke r=1")
    add("DarkTriD", f"{tri_d:.4f}", "json", u5_rel, "derived -ln(-C/2) from TRI7+1spoke r=1")
    add("DarkTriStretch", f"{tri_str:.4f}", "json", u5_rel, "derived d - ln(3/2) from TRI7+1spoke r=1")

    return macros, st.blobs


def main():
    macros, blobs = build_all()
    n_json = sum(1 for m in macros if m["kind"] == "json")
    n_other = len(macros) - n_json

    tex_lines = [
        "% paper5/numbers.tex -- AUTO-GENERATED by paper5/generate_numbers.py",
        "% Do not edit by hand. Every macro carries its source in numbers_manifest.json.",
        "",
    ]
    for m in macros:
        tex_lines.append(f"\\newcommand{{\\{m['macro']}}}{{{m['value']}}}")
    OUT_TEX.write_text("\n".join(tex_lines) + "\n", encoding="utf-8")

    manifest = {
        "generated_by": "paper5/generate_numbers.py",
        "artifacts_root_env": "RCF_ARTIFACTS (default ../../artifacts-)",
        "count": len(macros),
        "kind_counts": {"json": n_json, "exact_formula_or_design": n_other},
        "source_files": blobs,
        "macros": macros,
    }
    OUT_MAN.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(
        f"Generated {len(macros)} macros ({n_json} json, {n_other} exact_formula/design) "
        f"from {len(blobs)} committed JSON files -> {OUT_TEX.name}, {OUT_MAN.name}"
    )


if __name__ == "__main__":
    main()
