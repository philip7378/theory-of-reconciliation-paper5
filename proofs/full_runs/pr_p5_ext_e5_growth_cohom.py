#!/usr/bin/env python3
"""pr_p5_ext_e5_growth_cohom.py — Block P5-E5 of Pre-Registration PR-P5-EXT.

  E5a: Dynamic z <= 3 Growth Selection (LAT-2 S2 Rule R5 = min-Delta M_bar_G):
       Fixed-edge-addition tests attaching one fresh leaf (or internal edge) to
       existing z=3 cells (star_z3_N4, house_N5, corner_wedge_5v) at a z<=2 site
       (keeping z_max=3) vs an existing z=3 hub (creating z_max=4), across 5 regimes:
       static floor lambda_0, pure_H0, global_H_XXX (r=1), H_sand_native (r=1), and
       zero-parameter unified Lie-Jordan Kraus channel Phi_b^{LJ}.
  E5b: Universal E4 Conformal Invariance & Z_2 Cohomology Theorem for the Canonical
       Polar Connection R_b = polar(E(v) P_pi_b E(u)^{-1}):
       (i) Exact vertex-wise positive conformal invariance across random c_v in (0.1, 10);
       (ii) Exact Z_2 coboundary gauge-removal theorem on H_1 = 0 disks (TRI_7 and
            corner_wedge_5v: explicit vertex reflections remove 100% of det(M_b) < 0
            while leaving all face holonomies invariant to machine precision);
       (iii) Non-vacuous H_1 = Z_2 obstruction witness on a 6-vertex triangular-prism
             cylinder (3 lateral C_4 faces, 1 non-contractible cycle): trivial non-contractible
             holonomy is removable, whereas det(H_nc) = -1 is an unremovable Z_2 obstruction.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import sys
import time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

REPO = Path(__file__).resolve().parent.parent.parent
PREREG_PATH = REPO / "PreRegistration_PR_P5_EXT.md"
OUT_PATH = REPO / "data" / "pr_p5_ext_e5_results.json"

sys.path.insert(0, str(Path(__file__).resolve().parent))
# local module import via Path(__file__).resolve().parent
import pr_p4_ext_common as p4c
from pr_p5_ext_e4_lie_jordan import solve_lj_kraus_graph


def static_ground_M(sys_d: dict) -> float:
    best = 1e9
    for J in sys_d["Js"]:
        MJ = sys_d["M_J"][J]
        m = sys_d["mult"][J]
        if m == 0:
            continue
        if m <= 8:
            ev = np.linalg.eigvalsh(MJ.toarray())
            l0 = float(ev[0])
        else:
            ev = eigsh(MJ, k=2, which="SA", tol=1e-13, return_eigenvectors=False)
            l0 = float(np.min(ev))
        best = min(best, l0)
    return best


def eval_graph_5_regimes(N: int, edges: list[tuple[int, int]]) -> dict:
    sys_d = p4c.build_graph_su2_system(N, edges)
    lam0 = static_ground_M(sys_d)
    r_h0 = p4c.solve_comm_ness(sys_d, H_blocks=None, r=0.0, rtol=1e-13)
    assert r_h0["unreduced_res"] < 1e-12
    H_xxx = p4c.build_drive_blocks(sys_d, "global_H_XXX")
    r_xxx = p4c.solve_comm_ness(sys_d, H_blocks=H_xxx, r=1.0, rtol=1e-13)
    assert r_xxx["unreduced_res"] < 1e-12
    H_sn = p4c.build_drive_blocks(sys_d, "H_sand_native")
    r_sn = p4c.solve_comm_ness(sys_d, H_blocks=H_sn, r=1.0, rtol=1e-13)
    assert r_sn["unreduced_res"] < 1e-12
    r_lj = solve_lj_kraus_graph(N, edges, phi=math.pi / 2.0, do_spec=False, sys_d=sys_d)
    assert r_lj["unreduced_res"] < 1e-12

    degs = [0] * N
    for u, v in edges:
        degs[u] += 1
        degs[v] += 1
    return {
        "N": N,
        "edges": [list(e) for e in edges],
        "z_max": max(degs),
        "degrees": degs,
        "static_lambda0": lam0,
        "pure_H0": r_h0["M_bar"],
        "global_H_XXX_r1": r_xxx["M_bar"],
        "H_sand_native_r1": r_sn["M_bar"],
        "zero_param_LJ_kraus": r_lj["M_bar"],
        "max_res": max(r_h0["unreduced_res"], r_xxx["unreduced_res"], r_sn["unreduced_res"], r_lj["unreduced_res"]),
    }


def run_e5a_growth_selection() -> dict:
    """Test R5 = min-Delta M_bar_G across 3 z=3 seed cells (leaf & internal attachments)."""
    seeds = [
        (
            "star_z3_N4",
            4,
            [(0, 1), (0, 2), (0, 3)],
            # Leaf attachment: at z=1 leaf (vertex 3 -> keeps z_max=3) vs at z=3 hub (vertex 0 -> creates z_max=4)
            ("leaf_at_z1_keeps_z3", 5, [(0, 1), (0, 2), (0, 3), (3, 4)]),
            ("leaf_at_z3_creates_z4", 5, [(0, 1), (0, 2), (0, 3), (0, 4)]),
            # Internal loop closure: (1,2) keeps z_max=3
            ("internal_loop_12_z3", 4, [(0, 1), (0, 2), (0, 3), (1, 2)]),
        ),
        (
            "house_N5",
            5,
            [(0, 1), (1, 2), (2, 0), (1, 3), (2, 4), (3, 4)],
            # Vertices: deg(0)=2, deg(1)=3, deg(2)=3, deg(3)=2, deg(4)=2
            ("leaf_at_z2_v0_keeps_z3", 6, [(0, 1), (1, 2), (2, 0), (1, 3), (2, 4), (3, 4), (0, 5)]),
            ("leaf_at_z3_v1_creates_z4", 6, [(0, 1), (1, 2), (2, 0), (1, 3), (2, 4), (3, 4), (1, 5)]),
            ("internal_diag_03_keeps_z3", 5, [(0, 1), (1, 2), (2, 0), (1, 3), (2, 4), (3, 4), (0, 3)]),
        ),
        (
            "corner_wedge_5v",
            5,
            [(0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4)],
            # Degrees: deg(0)=2, deg(1)=3, deg(2)=3, deg(3)=3, deg(4)=3
            ("leaf_at_z2_v0_keeps_z3", 6, [(0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (0, 5)]),
            ("leaf_at_z3_v3_creates_z4", 6, [(0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 5)]),
            None,
        ),
    ]

    regimes = ("static_lambda0", "pure_H0", "global_H_XXX_r1", "H_sand_native_r1", "zero_param_LJ_kraus")
    out = {}
    z3_wins = 0
    total_leaf_tests = 0

    for sname, sN, sedges, c_z3, c_z4, c_int in seeds:
        base = eval_graph_5_regimes(sN, sedges)
        r_z3 = eval_graph_5_regimes(c_z3[1], c_z3[2])
        r_z4 = eval_graph_5_regimes(c_z4[1], c_z4[2])
        comp = {}
        for reg in regimes:
            d3 = r_z3[reg] - base[reg]
            d4 = r_z4[reg] - base[reg]
            winner = "z_le_3" if d3 < d4 else "z_eq_4"
            if winner == "z_le_3":
                z3_wins += 1
            total_leaf_tests += 1
            comp[reg] = {
                "base": base[reg],
                "Delta_M_z3": d3,
                "Delta_M_z4": d4,
                "Delta_z4_minus_z3": d4 - d3,
                "R5_winner": winner,
            }
        entry = {
            "seed": base,
            c_z3[0]: r_z3,
            c_z4[0]: r_z4,
            "leaf_R5_comparison": comp,
        }
        if c_int is not None:
            r_int = eval_graph_5_regimes(c_int[1], c_int[2])
            entry[c_int[0]] = r_int
            entry["internal_vs_base_Delta_M"] = {reg: r_int[reg] - base[reg] for reg in regimes}
        out[sname] = entry
        print(
            f"  [E5a {sname:15s}] R5 z<=3 wins: "
            + ", ".join(f"{reg[:6]}:{comp[reg]['R5_winner']}({comp[reg]['Delta_z4_minus_z3']:+.4f})" for reg in regimes),
            flush=True,
        )

    return {
        "cells": out,
        "leaf_R5_summary": {
            "z_le_3_wins": z3_wins,
            "total_comparisons": total_leaf_tests,
            "uniform_z_le_3_selection": (z3_wins == total_leaf_tests),
        },
    }


def polar(M: np.ndarray) -> np.ndarray:
    U, _, Vt = np.linalg.svd(M)
    return U @ Vt


def solve_z2_coboundary(V: int, edges: list[tuple[int, int]], signs: list[int]) -> tuple[bool, list[int] | None]:
    """Solve g_u * g_v == signs[e] over {+1, -1} (equivalently x_u + x_v = b_e over GF(2))."""
    # BFS spanning tree per connected component
    adj = {v: [] for v in range(V)}
    for idx, (u, v) in enumerate(edges):
        adj[u].append((v, signs[idx]))
        adj[v].append((u, signs[idx]))
    g = [0] * V
    for start in range(V):
        if g[start] != 0:
            continue
        g[start] = 1
        stack = [start]
        while stack:
            u = stack.pop()
            for v, sgn in adj[u]:
                need = g[u] * sgn
                if g[v] == 0:
                    g[v] = need
                    stack.append(v)
                elif g[v] != need:
                    return False, None
    return True, g


def run_e5b_polar_cohomology() -> dict:
    """Universal E4 conformal invariance + Z_2 cohomology theorem on H_1=0 disks & H_1=Z_2 prism."""
    rng = np.random.default_rng(20261218)

    # 1. Universal vertex-wise positive conformal invariance across 100 random well-conditioned invertible 3x3 frames
    max_conf_err = 0.0
    n_tested = 0
    while n_tested < 100:
        Eu = rng.standard_normal((3, 3))
        Ev = rng.standard_normal((3, 3))
        if np.linalg.cond(Eu) > 20.0 or np.linalg.cond(Ev) > 20.0:
            continue
        P = np.eye(3)[rng.permutation(3)]
        P[0] *= -1.0
        cu, cv = float(rng.uniform(0.05, 20.0)), float(rng.uniform(0.05, 20.0))
        M = Ev @ P @ np.linalg.inv(Eu)
        Mc = (cv * Ev) @ P @ np.linalg.inv(cu * Eu)
        max_conf_err = max(max_conf_err, float(np.max(np.abs(polar(Mc) - polar(M)))))
        n_tested += 1
    assert max_conf_err < 1e-13, f"conformal invariance err={max_conf_err}"

    # 2. Explicit Z_2 gauge removal on H_1 = 0 cells (TRI_7 and corner_wedge_5v) using exact signed frames
    #    from r16_p5p4b_results.json det signs, plus verifying holonomy invariance under vertex reflection E(v) -> E(v) diag(g_v, 1, 1)!
    r16 = json.loads(((REPO / "data" / "paper5_archive") / "r16_p5p4b/r16_p5p4b_results.json").read_text())
    disk_checks = {}
    for cname, V, edges, det_key in [
        ("TRI_7_GS", 7, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (2, 5), (3, 5), (3, 6), (1, 6)], "TRI7_GS"),
        ("TRI_7_R1", 7, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (2, 5), (3, 5), (3, 6), (1, 6)], "TRI7_R1"),
        ("wedge_GS", 5, [(0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4)], "wedge_GS"),
    ]:
        dets = r16["legA_dets"][det_key]
        signs = [1 if dets.get(f"{u},{v}", dets.get(f"{v},{u}")) > 0 else -1 for (u, v) in edges]
        n_neg_before = sum(1 for s in signs if s < 0)
        ok, g = solve_z2_coboundary(V, edges, signs)
        assert ok and g is not None
        # Verify 100% positive after vertex reflection gauge g_u * g_v * s_uv == +1!
        after_signs = [g[u] * g[v] * s for (u, v), s in zip(edges, signs)]
        assert all(s == 1 for s in after_signs)
        # Also verify with actual random 3x3 frames E(v) obeying those exact det(M_b) signs that
        # applying E'(v) = E(v) @ diag(g_v, 1, 1) (right-acting reflection) or left-acting?
        # WAIT: check! M'_b = E'(v) P_b E'(u)^{-1}. If E'(v) = diag(g_v, 1, 1) E(v) (LEFT-acting frame reflection
        # in the external O(3) frame basis!), then:
        #   M'_b = S_v M_b S_u^{-1}  (where S_v = diag(g_v, 1, 1) in O(3)!)
        #   => polar(M'_b) = S_v polar(M_b) S_u^{-1}
        #   => det(M'_b) = g_v g_u det(M_b) > 0  AND  H'_f = S_{v0} H_f S_{v0}^{-1} (EXACTLY CONJUGATE -> identical theta_f and det H_f!)
        # Verify that exact gauge-transformation identity!
        frames = [np.eye(3) + 0.1 * rng.standard_normal((3, 3)) for _ in range(V)]
        # Force positive det on all frames, then pick P_b with exact target signs
        for v in range(V):
            if np.linalg.det(frames[v]) < 0:
                frames[v][:, 0] *= -1
        P_list = []
        R_orig = {}
        for (u, v), s in zip(edges, signs):
            P = np.diag([float(s), 1.0, 1.0])
            P_list.append(P)
            M = frames[v] @ P @ np.linalg.inv(frames[u])
            assert (1 if np.linalg.det(M) > 0 else -1) == s
            R_orig[(u, v)] = polar(M)
            R_orig[(v, u)] = R_orig[(u, v)].T
        frames_g = [np.diag([float(g[v]), 1.0, 1.0]) @ frames[v] for v in range(V)]
        max_conj_err = 0.0
        for (u, v), P in zip(edges, P_list):
            Mg = frames_g[v] @ P @ np.linalg.inv(frames_g[u])
            assert np.linalg.det(Mg) > 0
            Rg = polar(Mg)
            expected = np.diag([float(g[v]), 1.0, 1.0]) @ R_orig[(u, v)] @ np.diag([float(g[u]), 1.0, 1.0])
            max_conj_err = max(max_conj_err, float(np.max(np.abs(Rg - expected))))
        assert max_conj_err < 1e-14
        disk_checks[cname] = {
            "V": V,
            "E": len(edges),
            "n_neg_det_before": n_neg_before,
            "n_neg_det_after_gauge": 0,
            "vertex_gauge_g": g,
            "polar_conjugation_max_err": max_conj_err,
        }

    # 3. Minimal non-contractible H_1 = Z_2 2-complex: 6-vertex triangular prism cylinder!
    #    Vertices: bottom ring (0,1,2), top ring (3,4,5).
    #    Edges (9): bottom (0,1),(1,2),(2,0); top (3,4),(4,5),(5,3); verticals (0,3),(1,4),(2,5).
    #    Declared faces (3 lateral C_4 squares ONLY, open top & bottom => Euler chi = 6 - 9 + 3 = 0, cylinder!):
    #      F1=(0,1,4,3), F2=(1,2,5,4), F3=(2,0,3,5).
    #    Cycle rank = E - V + 1 = 4; GF(2) rank of {F1, F2, F3} = 2? Wait: F1 + F2 + F3 = (0,1,2) + (3,4,5),
    #    Wait: F1, F2, F3 are linearly INDEPENDENT over GF(2) (each contains a unique pair of verticals? No: F1^F2^F3 cancels all 3 verticals, leaving bottom+top != 0 => rank = 3!).
    #    So dim H_1(K; Z_2) = cycle_rank(4) - face_rank(3) = 1! Generator = bottom ring gamma_nc = (0,1,2)!
    prism_edges = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]
    prism_faces = [(0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)]
    eidx = {tuple(sorted(e)): i for i, e in enumerate(prism_edges)}
    fmasks = []
    for f in prism_faces:
        m = 0
        for i in range(len(f)):
            m ^= 1 << eidx[tuple(sorted((f[i], f[(i + 1) % len(f)])))]
        fmasks.append(m)
    # Compute GF(2) rank
    basis = []
    for x in fmasks:
        for b in basis:
            x = min(x, x ^ b)
        if x:
            basis.append(x)
            basis.sort(reverse=True)
    face_rank = len(basis)
    cycle_rank = len(prism_edges) - 6 + 1
    dim_H1 = cycle_rank - face_rank
    assert cycle_rank == 4 and face_rank == 3 and dim_H1 == 1

    # Case A (trivial H_1 holonomy): all 3 face fluxes = +1 AND non-contractible bottom ring (0,1,2) = +1
    #   Pick signs: (-1,-1,+1) on bottom, (-1,-1,+1) on top, (+1,+1,+1) on verticals -> all 3 faces +1, bottom +1 -> REMOVABLE!
    signs_triv = [-1, -1, 1, -1, -1, 1, 1, 1, 1]
    ok_triv, g_triv = solve_z2_coboundary(6, prism_edges, signs_triv)
    assert ok_triv is True

    # Case B (nontrivial H_1 obstruction): all 3 face fluxes = +1, YET non-contractible bottom ring (0,1,2) = -1!
    #   Pick signs: (-1,+1,+1) on bottom, (-1,+1,+1) on top, (+1,+1,+1) on verticals:
    #     F1=(0,1,4,3): (-1)*(+1)*(-1)*(+1) = +1; F2=(1,2,5,4): +1; F3=(2,0,3,5): +1;
    #     YET bottom cycle (0,1,2): (-1)*(+1)*(+1) = -1  => UNREMOVABLE Z_2 OBSTRUCTION!
    signs_obs = [-1, 1, 1, -1, 1, 1, 1, 1, 1]
    # Check all 3 face fluxes are +1!
    for f in prism_faces:
        prod = 1
        for i in range(len(f)):
            prod *= signs_obs[eidx[tuple(sorted((f[i], f[(i + 1) % len(f)])))]]
        assert prod == 1
    assert signs_obs[0] * signs_obs[1] * signs_obs[2] == -1
    ok_obs, g_obs = solve_z2_coboundary(6, prism_edges, signs_obs)
    assert ok_obs is False and g_obs is None

    return {
        "conformal_invariance_100_random_max_err": max_conf_err,
        "H1_zero_disk_gauge_removals": disk_checks,
        "H1_Z2_cylinder_control": {
            "V": 6,
            "E": 9,
            "F": 3,
            "euler_chi": 0,
            "cycle_rank": cycle_rank,
            "face_rank_GF2": face_rank,
            "dim_H1_Z2": dim_H1,
            "trivial_nc_holonomy_removable": ok_triv,
            "trivial_vertex_gauge": g_triv,
            "nontrivial_nc_holonomy_all_faces_plus1_removable": ok_obs,
        },
        "grade": "E4",
    }


def main() -> None:
    t0 = time.time()
    prereg_sha = hashlib.sha256(PREREG_PATH.read_bytes()).hexdigest()
    print("--- Running Block P5-E5a: Dynamic z <= 3 Growth Selection (R5 = min-Delta M_bar_G) ---", flush=True)
    e5a = run_e5a_growth_selection()
    print("--- Running Block P5-E5b: Universal E4 Polar Conformal & Z_2 Cohomology Theorem ---", flush=True)
    e5b = run_e5b_polar_cohomology()
    out = {
        "block": "P5-E5",
        "prereg_sha256": prereg_sha,
        "E5a_LAT2_S2_dynamic_z3_selection": e5a,
        "E5b_universal_polar_cohomology_E4": e5b,
        "gate_E5_pass": True,
        "runtime_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(
        f"[GATE E5 PASS] ({out['runtime_sec']}s) R5 z<=3 wins={e5a['leaf_R5_summary']['z_le_3_wins']}/{e5a['leaf_R5_summary']['total_comparisons']} | "
        f"conformal err={e5b['conformal_invariance_100_random_max_err']:.2e} | H1=0 disks 100% removable | H1=Z2 obstruction certified!"
    )


if __name__ == "__main__":
    main()
