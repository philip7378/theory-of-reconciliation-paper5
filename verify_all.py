#!/usr/bin/env python3
"""verify_all.py — Standalone offline verification runner for Paper V (Rev. v2.2) & PR-P5-EXT.

Runs the original pre-registered verification suites sequentially (leaving all locked
pre-registration and sealed archival JSON files byte-for-byte untouched), followed by
a clearly separated post-audit addendum verification block:
  1. proofs/verify_paper5_core.py          — Clean-room retirement of UNPUSHED-ARCHIVED
                                             dependencies (T-IDENT 61/61, Two-Channel Link EoS,
                                             EXIT-B tip control, R-1 Tr(W_G)=0, R-6 halo stretches,
                                             P5-C4.4 A1 SVD, Adjudication Correction #13 r16 & r14
                                             trace-1 checks) + 16 archival JSON SHA-256 and
                                             101/101 manuscript/numbers.tex macro provenance.
  2. proofs/verify_pr_p5_ext.py            — Unchanged PR-P5-EXT SHA-256 lock & 6/6 blind-gate
                                             manifest (GATE E1..E6: PASS, including sealed 14/15
                                             historical P5-E5a pairwise certificate) + live E1..E6.
  [POST-AUDIT ADDENDUM]
  3. proofs/verify_post_audit_addendum.py  — Separated post-audit verification of the additive
                                             full-orbit P5-E5a census (15/15 across the 3 tested
                                             seed cells & 5 regimes, PART1_ERRATA.md T1-4) and
                                             programmatic BFS hop-distance audit (T2-3).

Complete pure-CPU generator scripts (pr_p5_ext_e1..e6*.py and additive
pr_p5_ext_e5a_full_orbits.py) are bundled in proofs/full_runs/ with zero hard-coded host paths.
"""
from __future__ import annotations

from pathlib import Path
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parent

PREREG_SCRIPTS = [
    ("1/2", "proofs/verify_paper5_core.py", "Paper V Core E4/E3 Theorems & 16-JSON / 101-Macro Audit"),
    ("2/2", "proofs/verify_pr_p5_ext.py", "PR-P5-EXT SHA-256, Live E1-E6 & Full 6-JSON Audit (Unchanged Blind Gates)"),
]

POST_AUDIT_SCRIPTS = [
    (
        "POST-AUDIT ADDENDUM",
        "proofs/verify_post_audit_addendum.py",
        "P5-E5a-FULL Complete-Orbit Census (15/15) & T2-3 BFS Hop Audit",
    ),
]


def main() -> None:
    t0 = time.time()
    print("=" * 88, flush=True)
    print("THE THEORY OF RECONCILIATION — PART I, PAPER V (REV. v2.2) + COMPANION PROOF NOTE", flush=True)
    print("Standalone Offline Machine-Verification Suite | DOI: 10.5281/zenodo.25509692", flush=True)
    print("=" * 88, flush=True)

    for idx, rel, desc in PREREG_SCRIPTS:
        ts = time.time()
        print(f"\n>>> [{idx}] {desc} ({rel})", flush=True)
        proc = subprocess.run([sys.executable, str(REPO / rel)], cwd=str(REPO))
        if proc.returncode != 0:
            print(f"\n[ERROR] Step {idx} ({rel}) exited with code {proc.returncode}", flush=True)
            sys.exit(proc.returncode)
        print(f"<<< [{idx}] PASSED in {time.time() - ts:.2f}s", flush=True)

    print("\n" + "-" * 88, flush=True)
    print("POST-AUDIT ADDENDUM BLOCK (SEPARATED FROM SEALED PR-P5-EXT BLIND GATES E1-E6)", flush=True)
    print("-" * 88, flush=True)

    for idx, rel, desc in POST_AUDIT_SCRIPTS:
        ts = time.time()
        print(f"\n>>> [{idx}] {desc} ({rel})", flush=True)
        proc = subprocess.run([sys.executable, str(REPO / rel)], cwd=str(REPO))
        if proc.returncode != 0:
            print(f"\n[ERROR] Step {idx} ({rel}) exited with code {proc.returncode}", flush=True)
            sys.exit(proc.returncode)
        print(f"<<< [{idx}] PASSED in {time.time() - ts:.2f}s", flush=True)

    print("\n" + "=" * 88, flush=True)
    print(f"ALL PAPER V PRE-REGISTERED (2/2) + POST-AUDIT (1/1) SUITES PASSED IN {time.time() - t0:.2f}s (EXIT 0)", flush=True)
    print("=" * 88, flush=True)


if __name__ == "__main__":
    main()
