#!/usr/bin/env python3
"""pr_p5_ext_e5a_full_orbits.py — Post-Audit Additive Full-Orbit Census for P5-E5a (T1-4).

Under strict No-Retrofit hygiene, the original pre-registered runner
(`proofs/full_runs/pr_p5_ext_e5_growth_cohom.py`) and its sealed certificate
(`data/pr_p5_ext_e5_results.json`, 14/15 historical pairwise comparisons) are left
100% untouched.

This standalone post-audit addendum evaluates EVERY graph-automorphism orbit of
single-leaf attachments on the three tested z_max=3 seed cells:
  - star_z3_N4      (2 orbits: v=3 [z=1->z_max=3], v=0 [z=3->z_max=4])
  - house_N5        (3 orbits: v=0 [z=2 apex], v=3 [z=2 square base, omitted in original pairwise run], v=1 [z=3 hub])
  - corner_wedge_5v (3 orbits: v=0 [z=2 apex], v=1 [z=3 triangle-side hub], v=3 [z=3 spine hub])
across all 5 regimes:
  static_lambda0, pure_H0, global_H_XXX_r1, H_sand_native_r1, zero_param_LJ_kraus.

Writes: data/pr_p5_ext_e5a_full_orbits.json
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parent.parent.parent
OUT_PATH = REPO / "data" / "pr_p5_ext_e5a_full_orbits.json"

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pr_p5_ext_e5_growth_cohom import eval_graph_5_regimes  # noqa: E402


def graph_automorphism_orbits(N: int, edges: list[tuple[int, int]]) -> list[list[int]]:
    """Compute exact vertex automorphism orbits of a small simple graph."""
    edge_set = {tuple(sorted(e)) for e in edges}
    parent = list(range(N))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)

    for perm in itertools.permutations(range(N)):
        if all(tuple(sorted((perm[u], perm[v]))) in edge_set for u, v in edge_set):
            for v in range(N):
                union(v, perm[v])

    groups: dict[int, list[int]] = {}
    for v in range(N):
        groups.setdefault(find(v), []).append(v)
    return [sorted(vs) for _, vs in sorted(groups.items())]


def run_full_orbit_census() -> dict:
    t0 = time.time()
    seeds = [
        ("star_z3_N4", 4, [(0, 1), (0, 2), (0, 3)]),
        ("house_N5", 5, [(0, 1), (1, 2), (2, 0), (1, 3), (2, 4), (3, 4)]),
        ("corner_wedge_5v", 5, [(0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4)]),
    ]
    regimes = ("static_lambda0", "pure_H0", "global_H_XXX_r1", "H_sand_native_r1", "zero_param_LJ_kraus")

    cells_out = {}
    full_orbit_z3_wins = 0
    total_tests = 0

    for sname, N, edges in seeds:
        orbits = graph_automorphism_orbits(N, edges)
        degs = [0] * N
        for u, v in edges:
            degs[u] += 1
            degs[v] += 1

        base = eval_graph_5_regimes(N, edges)
        orbit_results = {}
        for orb in orbits:
            rep = orb[0]
            # Pick canonical representative matching original P5-E5a labels where applicable
            if sname == "star_z3_N4" and 3 in orb:
                rep = 3
            elif sname == "corner_wedge_5v" and 3 in orb:
                rep = 3
            new_edges = edges + [(rep, N)]
            res = eval_graph_5_regimes(N + 1, new_edges)
            key = f"v{rep}_deg{degs[rep]}_zmax{res['z_max']}"
            orbit_results[key] = {
                "representative_vertex": rep,
                "orbit_vertices": orb,
                "parent_degree": degs[rep],
                "child_z_max": res["z_max"],
                "eval": res,
                "Delta_M": {reg: res[reg] - base[reg] for reg in regimes},
            }

        regime_summary = {}
        for reg in regimes:
            z3_cands = [(k, v["Delta_M"][reg], v["eval"][reg]) for k, v in orbit_results.items() if v["child_z_max"] <= 3]
            z4_cands = [(k, v["Delta_M"][reg], v["eval"][reg]) for k, v in orbit_results.items() if v["child_z_max"] == 4]
            best_z3 = min(z3_cands, key=lambda x: x[1])
            best_z4 = min(z4_cands, key=lambda x: x[1])
            margin = best_z4[1] - best_z3[1]
            winner = "z_le_3" if margin > 0.0 else "z_eq_4"
            if winner == "z_le_3":
                full_orbit_z3_wins += 1
            total_tests += 1
            regime_summary[reg] = {
                "base": base[reg],
                "best_z_le_3_orbit": best_z3[0],
                "best_z_le_3_Delta_M": best_z3[1],
                "best_z_le_3_M": best_z3[2],
                "best_z_eq_4_orbit": best_z4[0],
                "best_z_eq_4_Delta_M": best_z4[1],
                "best_z_eq_4_M": best_z4[2],
                "margin_best_z4_minus_best_z3": margin,
                "R5_global_winner": winner,
            }

        cells_out[sname] = {
            "N": N,
            "edges": [list(e) for e in edges],
            "degrees": degs,
            "automorphism_orbits": orbits,
            "seed": base,
            "orbits": orbit_results,
            "R5_full_orbit_comparison": regime_summary,
        }
        print(
            f"[FULL-ORBIT {sname:15s}] orbits={orbits} | "
            + ", ".join(
                f"{reg[:6]}:{regime_summary[reg]['best_z_le_3_orbit'].split('_')[0]}({regime_summary[reg]['margin_best_z4_minus_best_z3']:+.6f})"
                for reg in regimes
            ),
            flush=True,
        )

    payload = {
        "schema": "pr_p5_ext_e5a_full_orbits_post_audit_v1",
        "governance": (
            "Post-audit additive census (PART1_ERRATA.md T1-4). "
            "Preserves sealed pre-registered pr_p5_ext_e5_results.json (14/15 pairwise) untouched."
        ),
        "runtime_sec": round(time.time() - t0, 3),
        "cells": cells_out,
        "summary": {
            "full_orbit_z_le_3_wins": full_orbit_z3_wins,
            "total_comparisons": total_tests,
            "all_tested_cells_and_regimes_favor_z_le_3": (full_orbit_z3_wins == total_tests),
            "scope_note": (
                "Post-audit result across the 3 tested z_max=3 seed cells and 5 regimes; "
                "not a general growth law over arbitrary graphs."
            ),
        },
    }
    return payload


def main() -> None:
    res = run_full_orbit_census()
    OUT_PATH.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {OUT_PATH} ({OUT_PATH.stat().st_size} bytes)")
    print(
        f"Summary: {res['summary']['full_orbit_z_le_3_wins']}/{res['summary']['total_comparisons']} "
        f"full-orbit R5 wins for z_max <= 3 in {res['runtime_sec']}s"
    )


if __name__ == "__main__":
    main()
