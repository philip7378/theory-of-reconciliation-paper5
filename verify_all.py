#!/usr/bin/env python3
"""verify_all.py — Standalone offline verification runner for Paper V (Rev. v2.1) & PR-P5-EXT.

Runs both read-only verification suites sequentially with zero external repository
dependencies and leaves a 0-byte git diff:
  1. proofs/verify_paper5_core.py — Clean-room retirement of UNPUSHED-ARCHIVED dependencies
                                    (T-IDENT 61/61, Two-Channel Link EoS, EXIT-B tip control,
                                    R-1 Tr(W_G)=0, R-6 halo stretches, P5-C4.4 A1 SVD,
                                    Adjudication Correction #13 TRI_7 static GS diagnosis) +
                                    audit of all 16 archival Paper V JSON certificates and
                                    99/99 manuscript/numbers.tex macro provenance.
  2. proofs/verify_pr_p5_ext.py   — PR-P5-EXT SHA-256 lock & 6/6 blind-gate manifest +
                                    live first-principles checks across Blocks P5-E1..P5-E6
                                    (Paper II Thm A Item 3 E4 dichotomy, C_4/C_8 cone closure,
                                    Leg D & N=8 3-axis closure, No-Go XV / Defect D7 / Phi_LJ /
                                    9-regime TRI_7, dynamic z<=3 & H_1(K; Z_2) prism theorem,
                                    and N=2->3 Open Expansion 9-mode honesty probe).

Complete pure-CPU generator scripts (pr_p5_ext_e1..e6*.py) are bundled in proofs/full_runs/
with zero hard-coded host paths.
"""
from __future__ import annotations

from pathlib import Path
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parent

SCRIPTS = [
    ("1/2", "proofs/verify_paper5_core.py", "Paper V Core E4/E3 Theorems & 16-JSON / 99-Macro Audit"),
    ("2/2", "proofs/verify_pr_p5_ext.py", "PR-P5-EXT SHA-256, Live E1-E6 & Full 6-JSON Audit"),
]


def main() -> None:
    t0 = time.time()
    print("=" * 88, flush=True)
    print("THE THEORY OF RECONCILIATION — PART I, PAPER V (REV. v2.1) + COMPANION PROOF NOTE", flush=True)
    print("Standalone Offline Machine-Verification Suite | DOI: 10.5281/zenodo.25394331", flush=True)
    print("=" * 88, flush=True)

    for idx, rel, desc in SCRIPTS:
        ts = time.time()
        print(f"\n>>> [{idx}] {desc} ({rel})", flush=True)
        proc = subprocess.run([sys.executable, str(REPO / rel)], cwd=str(REPO))
        if proc.returncode != 0:
            print(f"\n[ERROR] Step {idx} ({rel}) exited with code {proc.returncode}", flush=True)
            sys.exit(proc.returncode)
        print(f"<<< [{idx}] PASSED in {time.time() - ts:.2f}s", flush=True)

    print("\n" + "=" * 88, flush=True)
    print(f"ALL 2/2 PAPER V VERIFICATION SUITES PASSED IN {time.time() - t0:.2f}s (EXIT 0)", flush=True)
    print("=" * 88, flush=True)


if __name__ == "__main__":
    main()
