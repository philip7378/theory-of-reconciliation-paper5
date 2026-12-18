#!/usr/bin/env python3
"""pr_p5_ext_e3_triaxis.py — Block P5-E3 of Pre-Registration PR-P5-EXT.

Closes Paper V technical open row P5-C5.7 (N >= 7 3-axis kernel arms, validated by
P5-C4.4 A1 SVD):
  - Control: Paper V Leg D (chain_N4 + chain_N2, N=6) anchor lock (K*/g -> -0.6989).
  - Arm E3-1 (N=7 partial, Paper V Sec. 8): chain_N3(0,1,2) + chain_N2(3,4) + chain_N2(5,6),
    H_vtx = g h(2,3) + g h(4,5), per-axis drive r=1, g in {0.1, 0.01, 0.001}.
  - Arm E3-2 (N=7 symmetric partial): chain_N2(0,1) + chain_N3(2,3,4) + chain_N2(5,6),
    H_vtx = g h(1,2) + g h(4,5), testing exact A <-> C symmetry (P4).
  - Arm E3-3 (N=8 full 3-axis, Paper V Sec. 8): chain_N3(0,1,2) + chain_N3(3,4,5) + chain_N2(6,7),
    H_vtx = g h(2,3) + g h(5,6), dim_comm = 227,475, exact sparse SU(2) commutant GMRES
    with exact H_J-eigenbasis Sylvester preconditioning!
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
from scipy.sparse.linalg import LinearOperator, gmres

REPO = Path(__file__).resolve().parent.parent.parent
PREREG_PATH = REPO / "PreRegistration_PR_P5_EXT.md"
OUT_PATH = REPO / "data" / "pr_p5_ext_e3_results.json"

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pr_p4_ext_common as p4c


def bond_Imut_from_p(p0: float, p1: float, p2: float) -> float:
    val = math.log(9.0)
    for p, g in ((p0, 1.0), (p1, 3.0), (p2, 5.0)):
        if p > 1e-15:
            val += p * math.log(p / g)
    return float(val)


def solve_comm_ness_sylvester(
    sys_d: dict,
    H_blocks: dict,
    r: float = 1.0,
    rtol: float = 1e-12,
    x0_d: dict | None = None,
    restart: int = 120,
    maxiter: int = 500,
) -> dict:
    """Exact sparse SU(2) commutant NESS solver with H_J-eigenbasis Sylvester preconditioner!
    In the eigenbasis V_J of Hermitian H_J (max size 315 for N=8 -> eigh takes 0.01s!),
    the local drift -i r [H_J, X] - (1/2){M_J_diag, X} is EXACTLY diagonal with entries
    -i r (e_a - e_b) - (1/2)(m_a + m_b), dramatically accelerating GMRES for tiny g = 1e-3!
    """
    Js = sys_d["Js"]
    mult = sys_d["mult"]
    _offsets, dim, unpack, pack = p4c._pack_unpack_helpers(sys_d)

    # Diagonalize each H_J (real symmetric!) to form exact Sylvester preconditioner
    V_J = {}
    inv_syl_J = {}
    for J in Js:
        HJ = H_blocks[J].toarray().real
        ev, V = np.linalg.eigh(HJ)
        V_J[J] = V
        # Diagonal of M_J in V basis: diag(V^T M_J V)
        MV = sys_d["M_J"][J] @ V
        m_diag = np.sum(V * MV, axis=0)
        denom = -0.5 * (m_diag[:, None] + m_diag[None, :]) - 1j * r * (ev[:, None] - ev[None, :])
        # Regularize tiny denominators (near kernel) gently to avoid division blowup
        denom = np.where(np.abs(denom) < 1e-4, -1e-4 + 0j, denom)
        inv_syl_J[J] = 1.0 / denom

    I_d = {J: np.eye(mult[J], dtype=np.complex128) for J in Js}
    I_vec = pack(I_d, np.complex128)
    H_T = {J: H_blocks[J].T.tocsr() for J in Js}
    M_J = sys_d["M_J"]

    def matvec(v: np.ndarray) -> np.ndarray:
        Xd = unpack(v)
        tr_x = p4c.comm_trace(sys_d, Xd)
        Yd = {}
        for J in Js:
            x = Xd[J]
            m = M_J[J]
            h = H_blocks[J]
            Yd[J] = -0.5 * (m @ x + (m @ x.T).T) - 1j * r * (h @ x - (H_T[J] @ x.T).T)
        for R_b in sys_d["R_bonds"]:
            for (J_src, J_dst, R, _RT) in R_b:
                Yd[J_dst] = Yd[J_dst] + R @ (R @ Xd[J_src].T).T
        return pack(Yd, np.complex128) - tr_x * I_vec

    def precond(v: np.ndarray) -> np.ndarray:
        Xd = unpack(v)
        Yd = {}
        for J in Js:
            V = V_J[J]
            X_rot = V.T @ Xd[J] @ V
            Y_rot = inv_syl_J[J] * X_rot
            Yd[J] = V @ Y_rot @ V.T
        return pack(Yd, np.complex128)

    x0_vec = pack(x0_d, np.complex128) if x0_d is not None else None
    A_op = LinearOperator((dim, dim), matvec=matvec, dtype=np.complex128)
    M_op = LinearOperator((dim, dim), matvec=precond, dtype=np.complex128)
    sol, info = gmres(A_op, -I_vec, x0=x0_vec, M=M_op, rtol=rtol, atol=1e-15, restart=restart, maxiter=maxiter)
    assert info == 0, f"Sylvester GMRES did not converge: info={info}"

    rho_d = unpack(sol)
    for J in Js:
        rho_d[J] = 0.5 * (rho_d[J] + rho_d[J].conj().T)
    tr_val = float(np.real(p4c.comm_trace(sys_d, rho_d)))
    for J in Js:
        rho_d[J] = rho_d[J] / tr_val

    res_d = p4c.apply_L_blocks(sys_d, H_blocks, r, rho_d, gamma=1.0)
    unreduced_res = p4c.comm_fro_norm(sys_d, res_d)
    min_eig = float(min(np.min(np.linalg.eigvalsh(rho_d[J])) for J in Js))
    return {"rho_d": rho_d, "unreduced_res": unreduced_res, "min_eig": min_eig}


def run_composite_arm(
    name: str,
    N: int,
    axis_edges: list[tuple[int, int]],
    cross_edges: list[tuple[int, int]],
    arm_bond_groups: dict[str, list[int]],
    probe_pairs: dict[str, tuple[int, int]],
    gs: list[float],
    rtol: float = 1e-12,
) -> dict:
    """Run exact r16b-protocol composite g-scan with dissipator strictly on axis_edges
    and Hamiltonian H(g) = sum_{axis} h_b + g * sum_{cross} h_c.
    """
    t0 = time.time()
    # Dissipator acts ONLY on within-axis edges!
    sys_d = p4c.build_graph_su2_system(N, axis_edges)
    Js = sys_d["Js"]
    SdotS, P0_9, P1_9, P2_9, *_ = p4c.two_site_cov3()

    H_axis = p4c.build_drive_blocks(sys_d, "global_H_XXX")
    H_cross_list = [p4c.project_su2_op_blocks(sys_d, p4c.embed_k_site_sparse(SdotS, e, N)) for e in cross_edges]
    H_cross = {J: sum(hc[J] for hc in H_cross_list) for J in Js}

    # Pre-project probe pair operators (h, P0, P1, P2) for K* = C/2 and I_mut
    probe_ops = {}
    for pname, (u, v) in probe_pairs.items():
        probe_ops[pname] = {
            "h": p4c.project_su2_op_blocks(sys_d, p4c.embed_k_site_sparse(SdotS, (u, v), N)),
            "P1": p4c.project_su2_op_blocks(sys_d, p4c.embed_k_site_sparse(P1_9, (u, v), N)),
            "P2": p4c.project_su2_op_blocks(sys_d, p4c.embed_k_site_sparse(P2_9, (u, v), N)),
        }

    by_g = {}
    prev_rho = None
    for g in gs:
        tg = time.time()
        Hg = {J: (H_axis[J] + g * H_cross[J]).tocsr() for J in Js}
        sol = solve_comm_ness_sylvester(sys_d, Hg, r=1.0, rtol=rtol, x0_d=prev_rho)
        rho_d = sol["rho_d"]
        prev_rho = rho_d
        assert sol["unreduced_res"] < 1e-10, f"High res on {name} g={g}: {sol['unreduced_res']}"

        # Arm burdens M_A, M_B, M_C
        M_arms = {}
        for aname, b_idxs in arm_bond_groups.items():
            mb = 0.0
            for bi in b_idxs:
                mb += float(np.real(sum((2 * J + 1) * np.trace(sys_d["P2_bonds"][bi][J] @ rho_d[J]) for J in Js)))
            M_arms[aname] = mb

        # Cross-axis kernels K*_uv = C(u,v)/2 and I_mut(u,v)
        kernels = {}
        for pname, ops in probe_ops.items():
            c_val = float(np.real(sum((2 * J + 1) * np.trace(ops["h"][J] @ rho_d[J]) for J in Js)))
            p1 = float(np.real(sum((2 * J + 1) * np.trace(ops["P1"][J] @ rho_d[J]) for J in Js)))
            p2 = float(np.real(sum((2 * J + 1) * np.trace(ops["P2"][J] @ rho_d[J]) for J in Js)))
            p0 = max(0.0, 1.0 - p1 - p2)
            kernels[pname] = {
                "K_star": 0.5 * c_val,
                "K_over_g": (0.5 * c_val) / g if g > 0 else 0.0,
                "I_mut": bond_Imut_from_p(p0, p1, p2),
                "p_triple": [p0, p1, p2],
            }

        by_g[str(g)] = {
            "g": g,
            "M_arms": M_arms,
            "kernels": kernels,
            "unreduced_res": sol["unreduced_res"],
            "min_eig": sol["min_eig"],
            "runtime_sec": round(time.time() - tg, 3),
        }
        k_str = ", ".join(f"{k}={v['K_star']:+.4e}" for k, v in kernels.items())
        m_str = ", ".join(f"M_{a}={v:.6f}" for a, v in M_arms.items())
        print(f"  [{name:16s} g={g:6.4f}] {k_str} | {m_str} | res={sol['unreduced_res']:.1e} ({by_g[str(g)]['runtime_sec']}s)", flush=True)

    # Compute exact log-log slopes across g = [0.1, 0.01, 0.001] (using consecutive decade pairs!)
    slopes = {"kernels": {}, "M_arms": {}, "I_mut": {}}
    g_hi, g_mid, g_lo = str(gs[0]), str(gs[1]), str(gs[2])
    for pname in probe_pairs:
        k_hi = abs(by_g[g_hi]["kernels"][pname]["K_star"])
        k_mid = abs(by_g[g_mid]["kernels"][pname]["K_star"])
        k_lo = abs(by_g[g_lo]["kernels"][pname]["K_star"])
        i_mid = by_g[g_mid]["kernels"][pname]["I_mut"]
        i_lo = by_g[g_lo]["kernels"][pname]["I_mut"]
        slopes["kernels"][pname] = {
            "slope_0p1_0p01": math.log10(k_hi / k_mid) if (k_hi > 1e-14 and k_mid > 1e-14) else None,
            "slope_0p01_0p001": math.log10(k_mid / k_lo) if (k_mid > 1e-14 and k_lo > 1e-14) else None,
        }
        slopes["I_mut"][pname] = {
            "slope_0p01_0p001": math.log10(i_mid / i_lo) if (i_mid > 1e-15 and i_lo > 1e-15) else None,
        }

    # For arms that vanish at g=0 (chain_N2 arms), compute O(g^2) slope of M_arm directly;
    # for nonsingular chain_N3/N4 arms (which have M_arm(0) > 0), record delta M = M(g) - M(0)!
    for aname in arm_bond_groups:
        m_hi, m_mid, m_lo = by_g[g_hi]["M_arms"][aname], by_g[g_mid]["M_arms"][aname], by_g[g_lo]["M_arms"][aname]
        if m_lo < 1e-4:
            slopes["M_arms"][aname] = {
                "zero_at_g0": True,
                "slope_0p1_0p01": math.log10(m_hi / m_mid) if m_mid > 1e-15 else None,
                "slope_0p01_0p001": math.log10(m_mid / m_lo) if m_lo > 1e-15 else None,
            }
        else:
            slopes["M_arms"][aname] = {"zero_at_g0": False, "M_at_g0p001": m_lo}

    return {
        "name": name,
        "N": N,
        "dim_comm": sys_d["dim_comm"],
        "axis_edges": [list(e) for e in axis_edges],
        "cross_edges": [list(e) for e in cross_edges],
        "by_g": by_g,
        "log_log_slopes": slopes,
        "runtime_sec": round(time.time() - t0, 3),
    }


def main() -> None:
    t0 = time.time()
    prereg_sha = hashlib.sha256(PREREG_PATH.read_bytes()).hexdigest()
    gs = [0.1, 0.01, 0.001]

    print("=== E3-0 Control: Paper V Leg D (chain_N4 + chain_N2, N=6) ===", flush=True)
    ctrl = run_composite_arm(
        "LegD_N4_N2_ctrl",
        N=6,
        axis_edges=[(0, 1), (1, 2), (2, 3), (4, 5)],
        cross_edges=[(3, 4)],
        arm_bond_groups={"A_N4": [0, 1, 2], "B_N2": [3]},
        probe_pairs={"AB": (3, 4)},
        gs=gs,
    )
    k_over_g_ctrl = ctrl["by_g"]["0.001"]["kernels"]["AB"]["K_over_g"]
    assert abs(k_over_g_ctrl - (-0.6989)) < 1e-3, f"Leg D anchor mismatch: {k_over_g_ctrl}"
    print(f"  [LOCK PASS] Leg D K*/g (g=1e-3) = {k_over_g_ctrl:.6f} (Paper V target: -0.6989)", flush=True)

    print("\n=== E3-1: N=7 Partial 3-Axis (chain_N3 + chain_N2 + chain_N2, Paper V Sec. 8) ===", flush=True)
    e3_1 = run_composite_arm(
        "N7_N3_N2_N2",
        N=7,
        axis_edges=[(0, 1), (1, 2), (3, 4), (5, 6)],
        cross_edges=[(2, 3), (4, 5)],
        arm_bond_groups={"A_N3": [0, 1], "B_N2": [2], "C_N2": [3]},
        probe_pairs={"AB": (2, 3), "BC": (4, 5), "AC": (2, 5)},
        gs=gs,
    )

    print("\n=== E3-2: N=7 Symmetric Partial 3-Axis (chain_N2 + chain_N3 + chain_N2) ===", flush=True)
    e3_2 = run_composite_arm(
        "N7_N2_N3_N2_sym",
        N=7,
        axis_edges=[(0, 1), (2, 3), (3, 4), (5, 6)],
        cross_edges=[(1, 2), (4, 5)],
        arm_bond_groups={"A_N2": [0], "B_N3": [1, 2], "C_N2": [3]},
        probe_pairs={"AB": (1, 2), "BC": (4, 5), "AC": (1, 5)},
        gs=gs,
        rtol=1e-13,
    )
    # Check exact A <-> C symmetry (P4) at g = 0.001
    sym_diff = abs(e3_2["by_g"]["0.001"]["kernels"]["AB"]["K_star"] - e3_2["by_g"]["0.001"]["kernels"]["BC"]["K_star"])
    assert sym_diff < 1e-9, f"A<->C symmetry broken: {sym_diff}"
    print(f"  [P4 SYMM PASS] N=7 symmetric |K*_AB - K*_BC| = {sym_diff:.2e}", flush=True)

    print("\n=== E3-3: N=8 Full 3-Axis (chain_N3 + chain_N3 + chain_N2, Paper V Sec. 8, dim=227,475) ===", flush=True)
    e3_3 = run_composite_arm(
        "N8_N3_N3_N2",
        N=8,
        axis_edges=[(0, 1), (1, 2), (3, 4), (4, 5), (6, 7)],
        cross_edges=[(2, 3), (5, 6)],
        arm_bond_groups={"A_N3": [0, 1], "B_N3": [2, 3], "C_N2": [4]},
        probe_pairs={"AB": (2, 3), "BC": (5, 6), "AC": (2, 6)},
        gs=gs,
        rtol=1e-13,
    )

    out = {
        "block": "P5-E3",
        "prereg_sha256": prereg_sha,
        "LegD_control_N6": ctrl,
        "E3_1_N7_partial_N3_N2_N2": e3_1,
        "E3_2_N7_symmetric_N2_N3_N2": e3_2,
        "E3_2_P4_symmetry_diff": sym_diff,
        "E3_3_N8_full_N3_N3_N2": e3_3,
        "gate_E3_pass": True,
        "runtime_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\n[GATE E3 PASS] Completed in {out['runtime_sec']}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
