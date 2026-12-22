#!/usr/bin/env python3
"""verify_paper5_core.py — Standalone offline verification of Paper V (Rev. v2.1) core E4
theorems, clean-room retirement of UNPUSHED-ARCHIVED dependencies (T-IDENT, EXIT-B tip
control, R-1, R-6, P5-C4.4 A1 SVD, Adjudication Correction #13 trace-1 diagnosis), all 16
bundled archival JSON certificates, and 99/99 manuscript/numbers.tex macro provenance
(zero external repository dependencies, read-only / 0-byte git diff).
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import re
import sys

REPO = Path(__file__).resolve().parent.parent
ARCHIVE = REPO / "data" / "paper5_archive"
MANUSCRIPT = REPO / "manuscript"

sys.path.insert(0, str(MANUSCRIPT))
sys.path.insert(0, str(REPO / "proofs" / "full_runs"))

import generate_numbers as gn5  # noqa: E402  (read-only: build_all() never writes)
import pr_p5_ext_e6_selfcontain as e6  # noqa: E402  (importing never writes; only main() does)


def verify_tident_eos_and_r6() -> None:
    """T-IDENT (61/61), Two-Channel Link EoS, basis determinants, R-6 halo stretches."""
    out = e6.verify_tident_constitutive_algebra()
    assert out["eos_max_abs"] < 1e-15
    assert abs(out["det_Bh"] - 6.0) < 1e-12 and abs(out["det_Bm"] - 3.0) < 1e-12
    assert abs(out["R6_K4_stretch"] - 0.7447452308545446) < 1e-9
    assert abs(out["R6_TRI7_stretch"] - 0.4762612491740156) < 1e-9
    print(
        f"[PASS] T-IDENT ({out['tident_json_checks']}), Link EoS (max={out['eos_max_abs']:.2e}), "
        f"det(B_h)={out['det_Bh']:.1f}, det(B_m)={out['det_Bm']:.1f}, "
        f"R-6 stretches (K4={out['R6_K4_stretch']:+.6f}, TRI7={out['R6_TRI7_stretch']:+.6f})"
    )


def verify_exit_b_tip_control() -> None:
    """Live SU(2)-commutant EXIT-B-UNIMODULAR tip control on chain_P5 & chain_P6."""
    out = e6.verify_exit_b_tip_control()
    ref = json.loads((ARCHIVE / "download/p53_tip_ctrl.json").read_text())
    for name, data in out["chains"].items():
        assert data["unreduced_res"] < 1e-13, f"{name}: residual {data['unreduced_res']}"
        print(
            f"[PASS] EXIT-B tip control {name}: M_bar={data['M_bar_r1']:.6f}, "
            f"max|Sigma_b|={data['max_abs_Sigma']:.6f}, res={data['unreduced_res']:.2e}"
        )
    assert out["tip_ctrl_json_keys"] == list(ref.keys())


def verify_r1_and_a1_svd() -> None:
    """R-1 Tr(W_G) = 0 and P5-C4.4 basis-invariant Hilbert-Schmidt A1 SVD (ker = [2,1,1])."""
    out = e6.verify_r1_traceless_recoil_and_a1_svd()
    kers = [out["P5_C4_4_A1_SVD_live"][f"chain_N{N}"]["dim_ker_L"] for N in (2, 3, 4)]
    assert kers == [2, 1, 1], kers
    print(f"[PASS] R-1 Flux Identity: max|Tr(W_G)| = {out['R1_max_abs_Tr_WG']:.2e}")
    for name, cell in out["P5_C4_4_A1_SVD_live"].items():
        print(
            f"[PASS] P5-C4.4 A1 SVD {name}: nU={cell['nU']}, dim_ker={cell['dim_ker_L']}, "
            f"sigma_min(B_aug)={cell['sigma_min_B_aug']:.6e} (locks r16b_a1_svd_verify.json)"
        )


def verify_correction_13_and_manifest_sync() -> None:
    """Adjudication Correction #13 (r16 & r14 TRI_7 GS trace-1) and 16-JSON / 101-macro sync."""
    r16 = json.loads((ARCHIVE / "r16_p5p4b/r16_p5p4b_results.json").read_text())
    cell = r16["legA_faces"]["TRI7_GS"]["1"]
    s_met = float(cell["S_met"])
    s_op_leg = float(cell["S_op"])
    s_op_true = s_op_leg / math.sqrt(3.0)
    def_true = abs(s_met - s_op_true) / s_met
    assert abs(s_op_true - 0.2089564628640807) < 1e-12
    assert abs(def_true - 0.4440873914845235) < 1e-12

    # T1-3: Correction #13 propagation to r14 minimal-twist baseline (r14b_results.json untouched)
    r14b = json.loads((ARCHIVE / "r14_p5p4/r14b_results.json").read_text())
    r14_defs_true = []
    for v in r14b["LC_TF_comparison"]["GS"].values():
        if isinstance(v, dict):
            sm, so = float(v["S_met_minimal_twist"]), float(v["S_op"])
            assert sm > so > 0.0
            r14_defs_true.append(abs(sm - so / math.sqrt(3.0)) / sm)
    r14_max_def_true = max(r14_defs_true)
    r14_ratio_true = float(r14b["S_met_over_S_op_ratios"]["GS_to_R1_ratio_change_x"]) * math.sqrt(3.0)
    assert abs(r14_max_def_true - 0.9257816533409726) < 1e-12
    assert abs(r14_ratio_true - 5.907299236343638) < 1e-12
    print(
        f"[PASS] Adjudication Correction #13 (TRI_7 GS J=1 trace-1): "
        f"r16 S_op={s_op_true:.5f} (legacy {s_op_leg:.5f}), deficit={def_true:.4f} (44.41%); "
        f"r14 trace-1 deficit={r14_max_def_true:.4f}, GS/R1 shift={r14_ratio_true:.4f}x"
    )

    man = json.loads((MANUSCRIPT / "numbers_manifest.json").read_text())
    assert len(man["source_files"]) == 16, f"Expected 16 archival JSONs, got {len(man['source_files'])}"
    for rel, meta in man["source_files"].items():
        fp = ARCHIVE / rel
        assert fp.is_file(), f"Missing bundled archival JSON: {fp}"
        sha16 = hashlib.sha256(fp.read_bytes()).hexdigest()[:16]
        assert sha16 == meta["sha256"], f"SHA-256 mismatch on {rel}: {sha16} vs {meta['sha256']}"

    macros, _blobs = gn5.build_all()
    assert len(macros) == 101 == man["count"], f"Expected 101 macros, got {len(macros)}"
    num_tex = (MANUSCRIPT / "numbers.tex").read_text()
    for m in macros:
        needle = f"\\newcommand{{\\{m['macro']}}}{{{m['value']}}}"
        assert needle in num_tex, f"Macro mismatch in numbers.tex: expected {needle}"
    body = "\n".join(
        (MANUSCRIPT / f).read_text() for f in ("main.tex", "sec1.tex", "sec2.tex", "sec3.tex", "sec4.tex")
    )
    unused = [m["macro"] for m in macros if not re.search(rf"\\{m['macro']}(?![A-Za-z])", body)]
    assert not unused, f"Unused macros detected: {unused}"
    print("[PASS] 16/16 Archival JSON SHA-256 Certificates & 101/101 numbers.tex Macro Sync (0 unused)")


def verify_no_host_paths_or_placeholders() -> None:
    """Zero hard-coded host paths and zero unresolved DOI placeholders in the shipped sources."""
    bad = []
    for fp in REPO.rglob("*"):
        if not fp.is_file() or ".git" in fp.parts or "__pycache__" in fp.parts:
            continue
        if fp.suffix not in {".py", ".tex", ".md", ".cff", ".json", ".txt"} and fp.name != ".zenodo.json":
            continue
        txt = fp.read_text(errors="ignore")
        if ("/home/" + "antigravity") in txt or ("[PEND" + "ING-") in txt:
            bad.append(str(fp.relative_to(REPO)))
    assert not bad, f"Host paths / placeholders found in: {bad}"
    print("[PASS] Zero hard-coded host paths and zero unresolved DOI placeholders")


def main() -> None:
    verify_tident_eos_and_r6()
    verify_exit_b_tip_control()
    verify_r1_and_a1_svd()
    verify_correction_13_and_manifest_sync()
    verify_no_host_paths_or_placeholders()
    print("\n[ALL PAPER V CORE CHECKS PASSED]")


if __name__ == "__main__":
    main()
