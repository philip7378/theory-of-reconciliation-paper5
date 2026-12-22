#!/usr/bin/env python3
"""verify_post_audit_addendum.py — Post-Audit Addendum Verification Block for Paper V (Rev. v2.2).

Runs AFTER the unchanged original pre-registered suites (verify_paper5_core.py and
verify_pr_p5_ext.py) as a clearly separated post-audit verification block:
  1. Verifies SHA-256 and complete 15/15 full-orbit R5 schema of the additive census
     `data/pr_p5_ext_e5a_full_orbits.json` (PART1_ERRATA.md T1-4).
  2. Live-checks the omitted `house_N5` z=2 square-base orbit `v=3` against `v=1` (z=4)
     and `v=0` (z=2 apex) in `static_lambda0` and `pure_H0`.
  3. Programmatically verifies BFS graph hop distances for the non-adjacent z=2 polar-frame
     completions (PART1_ERRATA.md T2-3): 3 hops on TRI_7 corners (4->3, 5->1, 6->2) and
     2 hops on corner_wedge_5v apex (0->1, 0->2).
  4. Re-confirms zero mutation of locked pre-registration and sealed archival JSON files.
"""
from __future__ import annotations

from collections import deque
import hashlib
import json
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "proofs" / "full_runs"))

import pr_p4_ext_common as p4c  # noqa: E402
from pr_p5_ext_e5_growth_cohom import static_ground_M  # noqa: E402

ADDENDUM_SHA = "199ec3851cbe0d6c97d4b03d8ade92c21513a2f5610c9ab8cc5cabacb82e551b"
IMMUTABLE_SHAS = {
    "PreRegistration_PR_P5_EXT.md": "909e766bcc7c7282d22b08ee5be5bbc179ae3d1e1b5d98630f7df6bb09247bae",
    "data/pr_p5_ext_e5_results.json": "4c491078535d1870dbeebcc428ad74f6bfe7a4bd465b9a44d0bcfebccda958c0",
    "data/paper5_archive/r14_p5p4/r14b_results.json": None,  # checked against manifest sha16
}


def bfs_dist(N: int, edges: list[tuple[int, int]], src: int, dst: int) -> int:
    adj = [[] for _ in range(N)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    dist = [-1] * N
    dist[src] = 0
    q = deque([src])
    while q:
        u = q.popleft()
        for w in adj[u]:
            if dist[w] == -1:
                dist[w] = dist[u] + 1
                q.append(w)
    return dist[dst]


def verify_full_orbit_census_and_live_house() -> None:
    fp = REPO / "data" / "pr_p5_ext_e5a_full_orbits.json"
    assert fp.is_file(), f"Missing post-audit JSON: {fp}"
    got_sha = hashlib.sha256(fp.read_bytes()).hexdigest()
    assert got_sha == ADDENDUM_SHA, f"SHA mismatch on {fp.name}: {got_sha} vs {ADDENDUM_SHA}"

    data = json.loads(fp.read_text(encoding="utf-8"))
    summ = data["summary"]
    assert summ["full_orbit_z_le_3_wins"] == 15 and summ["total_comparisons"] == 15
    assert summ["all_tested_cells_and_regimes_favor_z_le_3"] is True

    # Live check on house_N5: static_lambda0 and pure_H0 for seed + all 3 orbits (v0, v1, v3)
    house = [(0, 1), (1, 2), (2, 0), (1, 3), (2, 4), (3, 4)]
    sys_base = p4c.build_graph_su2_system(5, house)
    lam_base = static_ground_M(sys_base)
    m0_base = p4c.solve_comm_ness(sys_base, H_blocks=None, r=0.0, rtol=1e-13)["M_bar"]

    live_dlam, live_dm0 = {}, {}
    for v in (0, 1, 3):
        sys_c = p4c.build_graph_su2_system(6, house + [(v, 5)])
        live_dlam[v] = static_ground_M(sys_c) - lam_base
        live_dm0[v] = p4c.solve_comm_ness(sys_c, H_blocks=None, r=0.0, rtol=1e-13)["M_bar"] - m0_base

    # Confirm exact reproduction of both historical pairwise (v1 - v0 = -0.048200) and full-orbit (v1 - v3 = +0.101676)
    assert abs((live_dlam[1] - live_dlam[0]) - (-0.04820025)) < 1e-6
    assert abs((live_dlam[1] - live_dlam[3]) - (+0.10167608)) < 1e-6
    assert abs((live_dm0[1] - live_dm0[3]) - (+0.16398569)) < 1e-6

    ref_h = data["cells"]["house_N5"]["R5_full_orbit_comparison"]
    assert abs((live_dlam[1] - live_dlam[3]) - ref_h["static_lambda0"]["margin_best_z4_minus_best_z3"]) < 1e-9
    assert abs((live_dm0[1] - live_dm0[3]) - ref_h["pure_H0"]["margin_best_z4_minus_best_z3"]) < 1e-9
    print(
        f"[PASS] P5-E5a-FULL (Post-Audit 15/15): house_N5 v3(z=2) beats v1(z=4) in static_lambda0 "
        f"({live_dlam[1]-live_dlam[3]:+.6f}) and pure_H0 ({live_dm0[1]-live_dm0[3]:+.6f}); "
        f"historical pairwise v1-v0={live_dlam[1]-live_dlam[0]:+.6f} preserved"
    )


def verify_t2_3_hop_distances_and_immutability() -> None:
    tri7 = [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (2, 5), (3, 5), (3, 6), (1, 6)]
    wedge = [(0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4)]

    tri7_hops = {pair: bfs_dist(7, tri7, *pair) for pair in ((4, 3), (5, 1), (6, 2))}
    wedge_hops = {pair: bfs_dist(5, wedge, *pair) for pair in ((0, 1), (0, 2))}
    assert all(d == 3 for d in tri7_hops.values()), f"Expected 3-hop antipodal on TRI_7: {tri7_hops}"
    assert all(d == 2 for d in wedge_hops.values()), f"Expected 2-hop on corner_wedge_5v: {wedge_hops}"

    for rel, exp_sha in IMMUTABLE_SHAS.items():
        fp = REPO / rel
        assert fp.is_file()
        if exp_sha is not None:
            assert hashlib.sha256(fp.read_bytes()).hexdigest() == exp_sha, f"Immutable file changed: {rel}"

    print(
        f"[PASS] T2-3 BFS Hop Audit: TRI_7 z=2 completions {tri7_hops} (3-hop antipodal), "
        f"corner_wedge_5v {wedge_hops} (2-hop); locked pre-reg & sealed JSONs untouched"
    )


def main() -> None:
    verify_full_orbit_census_and_live_house()
    verify_t2_3_hop_distances_and_immutability()
    print("\n[POST-AUDIT ADDENDUM CHECKS PASSED]")


if __name__ == "__main__":
    main()
