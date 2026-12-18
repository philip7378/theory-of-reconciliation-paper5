#!/usr/bin/env python3
"""pr_p5_ext_e4_lie_jordan.py — Block P5-E4 of Pre-Registration PR-P5-EXT.

Unified Lie-Jordan Closure:
  E4a: No-Go XV (GKSL Lie-Jordan Scale-Decoupling Theorem, E4) & Defect D7 Single-Bond
       Contraction Wall (Tr D_b = -45, Pi_b rank-16 idempotent, T_spin contraction, E4).
  E4b: Zero-Parameter Unified Lie-Jordan Kraus Channel Phi_b^{LJ} (K_{b,0} = P0 - i P1,
       K_{b,q} = L_{b,q}^{cov3}): exact completeness, canonical H_eff = -1/3 P0 + 1/9 P1,
       exact NESS/flux/chirality/spectroscopy across 8 graphs (including TRI_7), plus phi-sweep.
  E4c: Burden-Structure Optimization tradeoff (chain_N4, star_z3_N4, house_N5) AND
       exact TRI_7 Canonical Polar Connection R_b, theta_LC, S_met, S_op, and Levi-Civita
       deficit across 9 regimes (static GS, pure_H0, global_H_XXX, global_H_land,
       global_Lam_loc, global_H_curr, H_sand_native, H_sand_XXX, zero-param Phi_b^{LJ}).
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import sys
import time
import numpy as np
from scipy.linalg import eig
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, gmres, eigsh

REPO = Path(__file__).resolve().parent.parent.parent
PREREG_PATH = REPO / "PreRegistration_PR_P5_EXT.md"
OUT_PATH = REPO / "data" / "pr_p5_ext_e4_results.json"
ARTIFACTS = REPO / "data" / "paper5_archive"

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pr_p4_ext_common as p4c

TRI7_EDGES = [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (2, 5), (3, 5), (3, 6), (1, 6)]
FACES_TRI = {1: (0, 1, 4, 2), 2: (0, 2, 5, 3), 3: (0, 3, 6, 1)}


def bond_Imut_from_p(p0: float, p1: float, p2: float) -> float:
    val = math.log(9.0)
    for p, g in ((p0, 1.0), (p1, 3.0), (p2, 5.0)):
        if p > 1e-15:
            val += p * math.log(p / g)
    return float(val)


def run_e4a_nogo_xv_and_d7() -> dict:
    """Exact E4 proof checks for No-Go XV (GKSL Lie-Jordan decoupling) & Defect D7 wall."""
    SdotS, P0, P1, P2, _Lp1, _L0, _Lm1, Ls = p4c.two_site_cov3()
    Sx, Sy, Sz = p4c.spin1_ops()
    I3 = np.eye(3, dtype=np.complex128)
    I9 = np.eye(9, dtype=np.complex128)
    d = 9

    omega = np.eye(d, dtype=np.complex128).reshape(-1) / np.sqrt(d)
    P_perp = np.eye(d * d, dtype=np.complex128) - np.outer(omega, omega.conj())

    rng = np.random.default_rng(20261218)
    max_tp_err = 0.0
    max_koss_leak = 0.0
    D_sup = -0.5 * (np.kron(P2, I9) + np.kron(I9, P2.T)) + sum(np.kron(L, L.conj()) for L in Ls)
    J_D = D_sup.reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d * d, d * d)
    K_D = P_perp @ J_D @ P_perp

    for _ in range(25):
        A = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
        H = 0.5 * (A + A.conj().T)
        L_H = -1j * (np.kron(H, I9) - np.kron(I9, H.T))
        max_tp_err = max(max_tp_err, float(np.linalg.norm(omega.conj() @ L_H)))
        J_H = L_H.reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d * d, d * d)
        K_H = P_perp @ J_H @ P_perp
        max_koss_leak = max(max_koss_leak, float(np.linalg.norm(K_H, "fro")))
        for r in (-10.0, 1.0, 100.0):
            K_tot = P_perp @ (r * J_H + J_D) @ P_perp
            assert np.linalg.norm(K_tot - K_D, "fro") < 1e-12

    assert max_tp_err < 1e-14 and max_koss_leak < 1e-14

    def apply_Pi_dag(O: np.ndarray) -> np.ndarray:
        A0 = I9 - P2
        out = A0 @ O @ A0
        for L in Ls:
            out += L.conj().T @ O @ L
        return out

    S0z, S1z = np.kron(Sz, I3), np.kron(I3, Sz)
    T_spin = np.zeros((2, 2))
    for j, Op in enumerate((S0z, S1z)):
        Y = apply_Pi_dag(Op)
        T_spin[0, j] = float(np.real(np.trace(S0z @ Y) / np.trace(S0z @ S0z)))
        T_spin[1, j] = float(np.real(np.trace(S1z @ Y) / np.trace(S1z @ S1z)))
    ev_Tspin = np.linalg.eigvals(T_spin)

    Pi_sup = np.kron(I9 - P2, (I9 - P2).conj()) + sum(np.kron(L, L.conj()) for L in Ls)
    pi_eigs = np.linalg.eigvals(Pi_sup)
    n_one = int(np.sum(np.abs(pi_eigs - 1.0) < 1e-12))
    n_zero = int(np.sum(np.abs(pi_eigs) < 1e-12))
    assert n_one == 16 and n_zero == 65
    tr_Db = float(np.real(np.trace(D_sup)))
    assert abs(tr_Db - (-45.0)) < 1e-12

    return {
        "NoGo_XV_GKSL_decoupling": {
            "max_trace_pres_err_L_H": max_tp_err,
            "max_choi_kossakowski_leak_Pperp_JH_Pperp": max_koss_leak,
            "scale_freedom_r_in_R_verified": True,
            "grade": "E4",
        },
        "Defect_D7_single_bond_contraction_wall": {
            "Tr_D_b_81dim": tr_Db,
            "det_exp_t_Db_formula": "exp(-45 t) < 1 for all t > 0 (never unimodular det=1)",
            "Pi_b_rank": n_one,
            "Pi_b_nullity": n_zero,
            "T_spin_2x2_on_S0_S1": [[float(x) for x in row] for row in T_spin],
            "T_spin_eigs": [float(x.real) for x in sorted(ev_Tspin, key=lambda z: -z.real)],
            "T_spin_det": float(np.linalg.det(T_spin)),
            "grade": "E4",
        },
    }


def solve_lj_kraus_graph(
    N: int,
    edges: list[tuple[int, int]],
    phi: float = math.pi / 2.0,
    do_spec: bool = True,
    sys_d: dict | None = None,
) -> dict:
    """Solve exact NESS of zero-parameter unified Lie-Jordan Poisson-Kraus Lindbladian."""
    if sys_d is None:
        sys_d = p4c.build_graph_su2_system(N, edges)
    Js = sys_d["Js"]
    phase = complex(math.cos(phi), -math.sin(phi))
    K0_bonds = []
    for b in range(len(edges)):
        kb = {}
        for J in Js:
            m = sys_d["mult"][J]
            I_m = sp.eye(m, format="csr", dtype=np.complex128)
            P1_j = sys_d["P1_bonds"][b][J]
            P2_j = sys_d["P2_bonds"][b][J]
            P0_j = I_m - P1_j - P2_j
            kb[J] = (P0_j + phase * P1_j).tocsr()
        K0_bonds.append(kb)

    def apply_LJ(Xd: dict) -> dict:
        Y = {J: np.zeros((sys_d["mult"][J], sys_d["mult"][J]), dtype=np.complex128) for J in Js}
        for b in range(len(edges)):
            for J in Js:
                k = K0_bonds[b][J]
                Y[J] += k @ (k.conj() @ Xd[J].T).T - Xd[J]
            for (J_src, J_dst, R, _RT) in sys_d["R_bonds"][b]:
                Y[J_dst] += R @ (R @ Xd[J_src].T).T
        return Y

    _offsets, dim, unpack_fn, pack_fn = p4c._pack_unpack_helpers(sys_d)
    I_d = {J: np.eye(sys_d["mult"][J], dtype=np.complex128) for J in Js}
    I_vec = pack_fn(I_d, np.complex128)

    spec_info = {}
    if do_spec and dim <= 650:
        Lmat = p4c.materialize_comm_matrix(sys_d, apply_LJ, is_complex=True)
        evals, evecs = eig(Lmat)
        order = np.argsort(-evals.real)
        evals = evals[order]
        evecs = evecs[:, order]
        n_zero = int(np.sum(np.abs(evals) < 1e-10))
        rho_d = unpack_fn(evecs[:, 0])
        tr = p4c.comm_trace(sys_d, rho_d)
        for J in Js:
            rho_d[J] = rho_d[J] / tr
            rho_d[J] = 0.5 * (rho_d[J] + rho_d[J].conj().T)
        nz = evals[np.abs(evals) > 1e-10]
        gap = float(np.min(-nz.real)) if len(nz) else 0.0
        slow = nz[-nz.real <= 3.0 * gap + 1e-12]
        spec_info = {
            "n_zero_modes": n_zero,
            "spectral_gap": gap,
            "Q_slow": float(np.max(np.abs(slow.imag) / (-slow.real))) if len(slow) else 0.0,
            "Q_all": float(np.max(np.abs(nz.imag) / (-nz.real))) if len(nz) else 0.0,
        }
    elif dim <= 650:
        Lmat = p4c.materialize_comm_matrix(sys_d, apply_LJ, is_complex=True)
        tr_row = np.zeros(dim, dtype=np.complex128)
        for J in Js:
            m = sys_d["mult"][J]
            off = _offsets[J]
            for i in range(m):
                tr_row[off + i * m + i] = float(2 * J + 1)
        A_bord = Lmat - np.outer(I_vec, tr_row)
        sol = np.linalg.solve(A_bord, -I_vec)
        rho_d = unpack_fn(sol)
        tr = p4c.comm_trace(sys_d, rho_d)
        for J in Js:
            rho_d[J] = rho_d[J] / tr
            rho_d[J] = 0.5 * (rho_d[J] + rho_d[J].conj().T)
    else:
        diag_d = {}
        for J in Js:
            md = sys_d["M_J"][J].diagonal()
            diag_d[J] = -0.5 * (md[:, None] + md[None, :]) - 0.5
        inv_diag = 1.0 / pack_fn(diag_d, np.complex128)

        def matvec(v):
            Xd = unpack_fn(v)
            tr_x = p4c.comm_trace(sys_d, Xd)
            Yd = apply_LJ(Xd)
            return pack_fn(Yd, np.complex128) - tr_x * I_vec

        A_op = LinearOperator((dim, dim), matvec=matvec, dtype=np.complex128)
        M_op = LinearOperator((dim, dim), matvec=lambda v: inv_diag * v, dtype=np.complex128)
        sol, info = gmres(A_op, -I_vec, M=M_op, rtol=1e-14, atol=1e-16, restart=100, maxiter=800)
        assert info == 0, f"GMRES failed on LJ N={N}: info={info}"
        rho_d = unpack_fn(sol)
        tr = p4c.comm_trace(sys_d, rho_d)
        for J in Js:
            rho_d[J] = rho_d[J] / tr
            rho_d[J] = 0.5 * (rho_d[J] + rho_d[J].conj().T)

    res_fro = p4c.comm_fro_norm(sys_d, apply_LJ(rho_d))
    M_bar = float(np.real(sum((2 * J + 1) * np.trace(sys_d["M_J"][J] @ rho_d[J]) for J in Js)))
    s_phi = math.sin(phi)
    J_heff = 0.0
    for J in Js:
        m = sys_d["mult"][J]
        I_m = sp.eye(m, format="csr", dtype=np.float64)
        H_j = sp.csr_matrix((m, m), dtype=np.float64)
        for b in range(len(edges)):
            P1_j = sys_d["P1_bonds"][b][J]
            P2_j = sys_d["P2_bonds"][b][J]
            P0_j = I_m - P1_j - P2_j
            H_j = H_j + s_phi * ((-1.0 / 3.0) * P0_j + (1.0 / 9.0) * P1_j)
        M_j = sys_d["M_J"][J]
        comm = -1j * (H_j @ rho_d[J] - rho_d[J] @ H_j)
        J_heff += float(np.real((2 * J + 1) * np.trace(M_j @ comm)))

    imuts = []
    for b in range(len(edges)):
        p1 = float(np.real(sum((2 * J + 1) * np.trace(sys_d["P1_bonds"][b][J] @ rho_d[J]) for J in Js)))
        p2 = float(np.real(sum((2 * J + 1) * np.trace(sys_d["P2_bonds"][b][J] @ rho_d[J]) for J in Js)))
        p0 = max(0.0, 1.0 - p1 - p2)
        imuts.append(bond_Imut_from_p(p0, p1, p2))

    max_chi = 0.0
    if 3 <= N <= 5:
        triples = [(0, 1, 2)] if N == 3 else [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
        for trp in triples:
            csp = p4c.embed_k_site_sparse(p4c.chi3_local(), trp, N)
            cb = p4c.project_su2_op_blocks(sys_d, csp)
            cv = abs(float(np.real(sum((2 * J + 1) * np.trace(cb[J] @ rho_d[J]) for J in Js))))
            max_chi = max(max_chi, cv)

    return {
        "N": N,
        "dim_comm": dim,
        "phi": float(phi),
        "M_bar": M_bar,
        "J_Heff": J_heff,
        "avg_Imut": float(np.mean(imuts)),
        "max_abs_chi": max_chi,
        "unreduced_res": res_fro,
        "spectrum": spec_info,
        "rho_d": rho_d,
        "sys_d": sys_d,
    }


def compute_all_pair_C_comm(sys_d: dict, rho_d: dict, pair_h_blocks: dict) -> np.ndarray:
    N = sys_d["N"]
    Js = sys_d["Js"]
    C = np.zeros((N, N), dtype=np.float64)
    for (u, v), hb in pair_h_blocks.items():
        val = float(np.real(sum((2 * J + 1) * np.trace(hb[J] @ rho_d[J]) for J in Js)))
        C[u, v] = C[v, u] = val
    return C


def tri7_polar_connection_metrics(C_mat: np.ndarray, S_op_by_face: dict[int, float]) -> dict:
    """Exact clean-room Paper V Leg A Polar Connection on TRI_7 (matches r16_p5p4b_executor.py)."""
    GUARD = 1e-300

    def arms_of(v):
        return sorted(e[1] if e[0] == v else e[0] for e in TRI7_EDGES if v in e)

    def kernel_d(a, b):
        return -math.log(max(abs(C_mat[a, b]) / 2.0, GUARD))

    def gram_over(sites):
        G = np.eye(len(sites))
        for i, a in enumerate(sites):
            for j, b in enumerate(sites):
                if i != j:
                    G[i, j] = C_mat[a, b] / 2.0
        return G

    fr = {}
    for v in range(7):
        arms = arms_of(v)
        ports = arms if len(arms) == 3 else [1, 2, 3]
        G = gram_over(ports)
        ds = [kernel_d(v, p) for p in ports]
        S = np.outer(ds, ds) * G
        evv, Vv = np.linalg.eigh(S)
        E = (Vv * np.sqrt(np.maximum(evv, 0.0))) @ Vv.T
        fr[v] = {"ports": ports, "Gamma": G, "d": ds, "S": S, "E": E}

    def lock_matrix(u, v):
        pu, pv = fr[u]["ports"], fr[v]["ports"]
        iu, iv = pu.index(v), pv.index(u)
        rest_u = [k for k in range(3) if k != iu]
        rest_v = [k for k in range(3) if k != iv]
        inc = [set(f) for f in FACES_TRI.values() if u in f and v in f]

        def score(s, t):
            return sum(1 for F in inc if pu[s] in F and pv[t] in F)

        a0, a1 = rest_u
        b0, b1 = rest_v
        wA = score(a0, b0) + score(a1, b1)
        wB = score(a0, b1) + score(a1, b0)
        pairing = [(a0, b0), (a1, b1)] if wA >= wB else [(a0, b1), (a1, b0)]
        P = np.zeros((3, 3))
        P[iv, iu] = -1.0
        for (k, j) in pairing:
            P[j, k] = 1.0
        return P

    def polar(M):
        U, _, Vt = np.linalg.svd(M)
        return U @ Vt

    R_cache = {}
    for (a, b) in TRI7_EDGES:
        P = lock_matrix(a, b)
        M = fr[b]["E"] @ P @ np.linalg.inv(fr[a]["E"])
        R_cache[(a, b)] = polar(M)
        R_cache[(b, a)] = R_cache[(a, b)].T

    G0 = fr[0]["Gamma"]
    g12, g13, g23 = G0[0, 1], G0[0, 2], G0[1, 2]
    detG0 = float(np.linalg.det(G0))
    Om0 = 2.0 * math.atan2(math.sqrt(max(detG0, 0.0)), 1.0 + g12 + g13 + g23)

    face_out = {}
    for fname, cyc in FACES_TRI.items():
        nb = len(cyc)
        bonds = [(cyc[t], cyc[(t + 1) % nb]) for t in range(nb)]
        Rb = [R_cache[e] for e in bonds]
        H = Rb[nb - 1]
        for s in range(nb - 2, -1, -1):
            H = H @ Rb[s]
        theta = math.acos(max(-1.0, min(1.0, (float(np.trace(H)) - 1.0) / 2.0)))
        S_met = theta / Om0
        S_op = S_op_by_face[fname]
        deficit = abs(S_op - S_met) / abs(S_met) if abs(S_met) > 1e-15 else float("inf")
        face_out[str(fname)] = {
            "theta_deg": math.degrees(theta),
            "S_met": S_met,
            "S_op": S_op,
            "deficit": deficit,
            "detH": float(np.linalg.det(H)),
        }
    thetas = [v["theta_deg"] for v in face_out.values()]
    return {
        "detGamma_v0": detG0,
        "gamma_tips": float(G0[0, 1]),
        "Omega0": Om0,
        "d_bond01": float(fr[0]["d"][0]),
        "V3_v0": float(np.linalg.det(fr[0]["E"])),
        "S3_spread_deg": float(max(thetas) - min(thetas)),
        "faces": face_out,
    }


def main() -> None:
    t0 = time.time()
    prereg_sha = hashlib.sha256(PREREG_PATH.read_bytes()).hexdigest()

    # --- E4a: No-Go XV & Defect D7 ---
    e4a = run_e4a_nogo_xv_and_d7()
    print(f"[E4a PASS] No-Go XV (koss_leak={e4a['NoGo_XV_GKSL_decoupling']['max_choi_kossakowski_leak_Pperp_JH_Pperp']:.2e}) & D7 (Tr D_b=-45, Pi rank=16)")

    # --- E4b: Zero-Parameter Unified Lie-Jordan Kraus Channel Phi_b^{LJ} ---
    # Verify single-bond exact H_eff = -1/3 P0 + 1/9 P1
    _SdS, P0, P1, P2, _, _, _, Ls = p4c.two_site_cov3()
    K0 = P0 - 1j * P1
    comp_err = float(np.linalg.norm(K0.conj().T @ K0 + sum(L.conj().T @ L for L in Ls) - np.eye(9), "fro"))
    Lsup = np.kron(K0, K0.conj()) + sum(np.kron(L, L.conj()) for L in Ls) - np.eye(81, dtype=np.complex128)
    Q = np.zeros((9, 9), dtype=np.complex128)
    for i in range(9):
        for j in range(9):
            v = np.zeros(81, dtype=np.complex128)
            v[i * 9 + j] = 1.0
            Q[:, i] += (Lsup @ v).reshape(9, 9)[:, j]
    Q /= 9.0
    H_eff = 0.5j * (Q - Q.conj().T)
    H_exact = (-1.0 / 3.0) * P0 + (1.0 / 9.0) * P1
    heff_err = float(np.linalg.norm(H_eff - H_exact, "fro"))
    assert comp_err < 1e-14 and heff_err < 1e-14

    lj_graphs = {}
    for gname, N, edges in [
        ("chain_N3", 3, [(0, 1), (1, 2)]),
        ("chain_N4", 4, [(0, 1), (1, 2), (2, 3)]),
        ("ring_C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        ("star_z3_N4", 4, [(0, 1), (0, 2), (0, 3)]),
        ("K_4", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
        ("house_N5", 5, [(0, 1), (1, 2), (2, 0), (1, 3), (2, 4), (3, 4)]),
        ("star_N4_tail1", 5, [(0, 1), (0, 2), (0, 3), (3, 4)]),
    ]:
        r_lj = solve_lj_kraus_graph(N, edges, phi=math.pi / 2.0, do_spec=True)
        assert r_lj["unreduced_res"] < 1e-13
        lj_graphs[gname] = {k: v for k, v in r_lj.items() if k not in ("rho_d", "sys_d")}
        print(f"  [E4b LJ] {gname:14s}: M={r_lj['M_bar']:.6f} J_Heff={r_lj['J_Heff']:+.6f} |chi|={r_lj['max_abs_chi']:.6f} Q_sl={r_lj['spectrum'].get('Q_slow',0):.4f} res={r_lj['unreduced_res']:.1e}")

    # Phase sweep on chain_N4 & star_z3_N4
    phi_sweep = {"chain_N4": [], "star_z3_N4": []}
    for gname, edges in [("chain_N4", [(0, 1), (1, 2), (2, 3)]), ("star_z3_N4", [(0, 1), (0, 2), (0, 3)])]:
        sys_g = p4c.build_graph_su2_system(4, edges)
        for frac_pi in (0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 1.0):
            if gname == "chain_N4" and frac_pi in (0.0, 1.0):
                # At phi=0 (pure real P0+P1), chain_N4 has 2D kernel; at phi=pi (P0-P1), check via spec
                pass
            r_p = solve_lj_kraus_graph(4, edges, phi=frac_pi * math.pi, do_spec=True, sys_d=sys_g)
            phi_sweep[gname].append({
                "phi_over_pi": frac_pi,
                "n_zero": r_p["spectrum"]["n_zero_modes"],
                "M_bar": r_p["M_bar"],
                "J_Heff": r_p["J_Heff"],
                "avg_Imut": r_p["avg_Imut"],
                "max_abs_chi": r_p["max_abs_chi"],
                "Q_slow": r_p["spectrum"]["Q_slow"],
            })

    # --- E4c-1: Burden-Structure Tradeoff Scans ---
    def solve_comm_ness_small_exact(sys_g, H_blocks, r_val):
        """Exact bordered LU solve for small commutants (dim <= 650), immune to large-r stiffness."""
        Js_g = sys_g["Js"]
        _off, dim_g, unpack_g, pack_g = p4c._pack_unpack_helpers(sys_g)
        if dim_g > 200:
            try:
                return p4c.solve_comm_ness(sys_g, H_blocks=H_blocks if r_val > 0 else None, r=r_val, rtol=1e-13)
            except AssertionError:
                pass
        is_c = (H_blocks is not None and r_val != 0.0)
        dt = np.complex128 if is_c else np.float64
        def app(Xd):
            return p4c.apply_L_blocks(sys_g, H_blocks if is_c else None, r_val if is_c else 0.0, Xd)
        Lmat = p4c.materialize_comm_matrix(sys_g, app, is_complex=is_c)
        I_d = {J: np.eye(sys_g["mult"][J], dtype=dt) for J in Js_g}
        I_vec = pack_g(I_d, dt)
        tr_row = np.zeros(dim_g, dtype=dt)
        for J in Js_g:
            m = sys_g["mult"][J]
            off = _off[J]
            for i in range(m):
                tr_row[off + i * m + i] = float(2 * J + 1)
        sol = np.linalg.solve(Lmat - np.outer(I_vec, tr_row), -I_vec)
        rho_d = unpack_g(sol)
        tr_v = float(np.real(p4c.comm_trace(sys_g, rho_d)))
        for J in Js_g:
            rho_d[J] = 0.5 * (rho_d[J] + rho_d[J].conj().T) / tr_v
        res_fro = p4c.comm_fro_norm(sys_g, app(rho_d))
        M_bar = float(np.real(sum((2 * J + 1) * np.trace(sys_g["M_J"][J] @ rho_d[J]) for J in Js_g)))
        D_rho = [p4c.apply_bond_D_blocks(sys_g, b, rho_d) for b in range(len(sys_g["edges"]))]
        W_tot = 0.0
        J_tot = 0.0
        for b in range(len(sys_g["edges"])):
            pb = sys_g["P2_bonds"][b]
            for c in range(len(sys_g["edges"])):
                if c != b:
                    W_tot += float(np.real(sum((2 * J + 1) * np.trace(pb[J] @ D_rho[c][J]) for J in Js_g)))
            if is_c:
                J_tot += float(np.real(sum(
                    (2 * J + 1) * np.trace(pb[J] @ (-1j * r_val * (H_blocks[J] @ rho_d[J] - (H_blocks[J].T @ rho_d[J].T).T)))
                    for J in Js_g
                )))
        return {"rho_d": rho_d, "M_bar": M_bar, "W_tot": W_tot, "J_tot": J_tot, "unreduced_res": res_fro}

    tradeoffs = {}
    for gname, N, edges, drives, rs in [
        ("chain_N4", 4, [(0, 1), (1, 2), (2, 3)], ["global_H_XXX", "global_H_land", "global_H_curr"], [0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 2.0, 5.0, 15.0]),
        ("star_z3_N4", 4, [(0, 1), (0, 2), (0, 3)], ["global_H_XXX", "global_H_land", "global_H_curr", "H_sand_native", "H_sand_XXX"], [0.0, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 2.0, 5.0, 15.0]),
        ("house_N5", 5, [(0, 1), (1, 2), (2, 0), (1, 3), (2, 4), (3, 4)], ["global_H_XXX", "global_H_curr", "H_sand_native", "H_sand_XXX"], [0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0]),
    ]:
        sys_g = p4c.build_graph_su2_system(N, edges)
        Js = sys_g["Js"]
        tradeoffs[gname] = {}
        for drv in drives:
            Hb = p4c.build_drive_blocks(sys_g, drv)
            rows = []
            for r in rs:
                res = solve_comm_ness_small_exact(sys_g, Hb if r > 0 else None, r)
                assert res["unreduced_res"] < 1e-12, f"High res {res['unreduced_res']} on {gname}/{drv} r={r}"
                rho_d = res["rho_d"]
                imuts = []
                for b in range(len(edges)):
                    p1 = float(np.real(sum((2 * J + 1) * np.trace(sys_g["P1_bonds"][b][J] @ rho_d[J]) for J in Js)))
                    p2 = float(np.real(sum((2 * J + 1) * np.trace(sys_g["P2_bonds"][b][J] @ rho_d[J]) for J in Js)))
                    p0 = max(0.0, 1.0 - p1 - p2)
                    imuts.append(bond_Imut_from_p(p0, p1, p2))
                avg_I = float(np.mean(imuts))
                M, W, Jt = res["M_bar"], res["W_tot"], res["J_tot"]
                rows.append({
                    "r": r,
                    "M_bar": M,
                    "W_tot": W,
                    "J_tot": Jt,
                    "avg_Imut": avg_I,
                    "M_times_Imut": M * avg_I,
                    "J_times_Imut": Jt * avg_I,
                    "J_over_rM": Jt / (r * M) if (r > 0 and M > 1e-12) else 0.0,
                })
            tradeoffs[gname][drv] = rows

    # --- E4c-2: Driven TRI_7 Canonical Polar Connection Audit (9 states!) ---
    print("\n--- E4c-2: TRI_7 Canonical Polar Connection across 9 Regimes ---", flush=True)
    sys7 = p4c.build_graph_su2_system(7, TRI7_EDGES)
    Js7 = sys7["Js"]
    SdotS_9 = p4c.two_site_cov3()[0]
    pair_h7 = {}
    for u in range(7):
        for v in range(u + 1, 7):
            h_sp = p4c.embed_k_site_sparse(SdotS_9, (u, v), 7)
            pair_h7[(u, v)] = p4c.project_su2_op_blocks(sys7, h_sp)

    # Precompute K_rot(f) and K_rot(f)^2 blocks in SU(2) commutant for faces 1, 2, 3!
    # Note K_rot(f) = sum_{t=0}^3 i [h_{e_t}, h_{e_{t+1}}] is SU(2)-invariant!
    Krot_blocks = {}
    Krot2_blocks = {}
    for fname, cyc in FACES_TRI.items():
        nb = len(cyc)
        bonds = [(min(cyc[t], cyc[(t + 1) % nb]), max(cyc[t], cyc[(t + 1) % nb])) for t in range(nb)]
        Kb = {J: sp.csr_matrix((sys7["mult"][J], sys7["mult"][J]), dtype=np.complex128) for J in Js7}
        for t in range(nb):
            h1 = pair_h7[bonds[t]]
            h2 = pair_h7[bonds[(t + 1) % nb]]
            for J in Js7:
                Kb[J] = Kb[J] + 1j * (h1[J] @ h2[J] - h2[J] @ h1[J])
        Krot_blocks[fname] = Kb
        Krot2_blocks[fname] = {J: Kb[J] @ Kb[J] for J in Js7}

    def S_op_from_rho_d(rho_d: dict) -> dict[int, float]:
        out_sop = {}
        for fname in (1, 2, 3):
            m1 = float(np.real(sum((2 * J + 1) * np.trace(Krot_blocks[fname][J] @ rho_d[J]) for J in Js7)))
            m2 = float(np.real(sum((2 * J + 1) * np.trace(Krot2_blocks[fname][J] @ rho_d[J]) for J in Js7)))
            var = max(m2 - m1 * m1, 0.0)
            out_sop[fname] = math.sqrt(var / (64.0 / 9.0))
        return out_sop

    def avg_imut7(rho_d: dict) -> float:
        vals = []
        for b in range(len(TRI7_EDGES)):
            p1 = float(np.real(sum((2 * J + 1) * np.trace(sys7["P1_bonds"][b][J] @ rho_d[J]) for J in Js7)))
            p2 = float(np.real(sum((2 * J + 1) * np.trace(sys7["P2_bonds"][b][J] @ rho_d[J]) for J in Js7)))
            p0 = max(0.0, 1.0 - p1 - p2)
            vals.append(bond_Imut_from_p(p0, p1, p2))
        return float(np.mean(vals))

    # State 0: Static ground state of M_{TRI_7} (exact J=1 ground multiplet, mult 3!)
    rho7_gs = {J: np.zeros((sys7["mult"][J], sys7["mult"][J]), dtype=np.complex128) for J in Js7}
    best_lam = 1e9
    best_J, best_v = None, None
    for J in Js7:
        if sys7["mult"][J] == 0:
            continue
        MJ = sys7["M_J"][J]
        if sys7["mult"][J] <= 6:
            ev, vc = np.linalg.eigh(MJ.toarray())
            l0, v0 = float(ev[0]), vc[:, 0]
        else:
            ev, vc = eigsh(MJ, k=2, which="SA", tol=1e-13)
            idx = int(np.argmin(ev))
            l0, v0 = float(ev[idx]), vc[:, idx]
        if l0 < best_lam:
            best_lam, best_J, best_v = l0, J, v0
    assert best_J == 1
    rho7_gs[best_J] = np.outer(best_v, best_v.conj()) / (2 * best_J + 1)
    assert abs(float(np.real(p4c.comm_trace(sys7, rho7_gs))) - 1.0) < 1e-13

    tri7_audit = {}
    C_gs = compute_all_pair_C_comm(sys7, rho7_gs, pair_h7)
    pm_gs = tri7_polar_connection_metrics(C_gs, S_op_from_rho_d(rho7_gs))
    pm_gs["M_bar"] = best_lam
    pm_gs["J_tot"] = 0.0
    pm_gs["avg_Imut"] = avg_imut7(rho7_gs)
    tri7_audit["static_GS"] = pm_gs
    print(f"  [TRI7 static_GS] M={best_lam:.6f} theta={pm_gs['faces']['1']['theta_deg']:.4f} deg S_met={pm_gs['faces']['1']['S_met']:.5f} S_op={pm_gs['faces']['1']['S_op']:.5f} def={pm_gs['faces']['1']['deficit']:.4f}")

    # Verify exact anchor lock to Paper V r16_p5p4b_results.json + exact 16-digit diagnosis of
    # the legacy r14/r16 ExpectCore.expect(rho7_m0) factor-(2J+1)=3 trace bug on J=1 TRI7_GS!
    r16 = json.loads((ARTIFACTS / "r16_p5p4b/r16_p5p4b_results.json").read_text())
    r16_gs1 = r16["legA_faces"]["TRI7_GS"]["1"]
    assert abs(pm_gs["faces"]["1"]["theta_deg"] - r16_gs1["theta_deg"]) < 1e-9
    assert abs(pm_gs["faces"]["1"]["S_met"] - r16_gs1["S_met"]) < 1e-9
    sop_true = pm_gs["faces"]["1"]["S_op"]
    sop_buggy_repro = math.sqrt(3.0) * sop_true
    assert abs(sop_buggy_repro - r16_gs1["S_op"]) < 1e-12
    gs_bug_diag = {
        "ground_state_J": 1,
        "two_J_plus_1": 3,
        "true_trace1_S_op": sop_true,
        "true_trace1_deficit": pm_gs["faces"]["1"]["deficit"],
        "r16_sealed_S_op_buggy": r16_gs1["S_op"],
        "r16_sealed_deficit_buggy": r16_gs1["deficit"],
        "sqrt3_times_true_S_op": sop_buggy_repro,
        "reproduction_abs_err": abs(sop_buggy_repro - r16_gs1["S_op"]),
        "root_cause": "r16_p5p4b_executor.py:122,157 passed trace-1 S^z=0 matrix rho7_m0 (J=1) into ExpectCore.expect which multiplies each J-block by (2J+1)=3, inflating Var(K_rot) by 3 and S_op by sqrt(3) (while leaving theta_deg, S_met, J=0 wedge_GS, and all properly normalized NESS states including TRI7_R1 completely unaffected).",
    }
    print(f"  [CLEAN-ROOM CATCH!] TRI7_GS true S_op={sop_true:.6f} (def={pm_gs['faces']['1']['deficit']:.4f}) vs r16 buggy sqrt(3)*S_op={sop_buggy_repro:.6f} (err={gs_bug_diag['reproduction_abs_err']:.2e})", flush=True)

    # States 1..7: Linear GKSL NESS drives on TRI_7 (warm-started from pure_H0)
    rho_h0_warm = None
    for label, drv, r_val in [
        ("pure_H0", None, 0.0),
        ("global_H_XXX_r1", "global_H_XXX", 1.0),
        ("global_H_land_r1", "global_H_land", 1.0),
        ("global_Lam_loc_r1", "global_Lam_loc", 1.0),
        ("global_H_curr_r1", "global_H_curr", 1.0),
        ("H_sand_native_r1", "H_sand_native", 1.0),
        ("H_sand_XXX_r1", "H_sand_XXX", 1.0),
    ]:
        Hb = p4c.build_drive_blocks(sys7, drv) if drv is not None else None
        res = p4c.solve_comm_ness(sys7, H_blocks=Hb, r=r_val, rtol=1e-12, x0_d=rho_h0_warm)
        assert res["unreduced_res"] < 1e-12
        if label == "pure_H0":
            rho_h0_warm = res["rho_d"]
        C_st = compute_all_pair_C_comm(sys7, res["rho_d"], pair_h7)
        pm = tri7_polar_connection_metrics(C_st, S_op_from_rho_d(res["rho_d"]))
        pm["M_bar"] = res["M_bar"]
        pm["W_tot"] = res["W_tot"]
        pm["J_tot"] = res["J_tot"]
        pm["avg_Imut"] = avg_imut7(res["rho_d"])
        pm["unreduced_res"] = res["unreduced_res"]
        tri7_audit[label] = pm
        print(f"  [TRI7 {label:18s}] M={res['M_bar']:.6f} J={res['J_tot']:.5f} theta={pm['faces']['1']['theta_deg']:.4f} deg S_met={pm['faces']['1']['S_met']:.5f} S_op={pm['faces']['1']['S_op']:.5f} def={pm['faces']['1']['deficit']:.4f} res={res['unreduced_res']:.1e}", flush=True)

    # Verify exact anchor lock to Paper V r16_p5p4b_results.json on R1!
    assert abs(tri7_audit["global_H_XXX_r1"]["faces"]["1"]["theta_deg"] - r16["legA_faces"]["TRI7_R1"]["1"]["theta_deg"]) < 1e-3
    assert abs(tri7_audit["global_H_XXX_r1"]["faces"]["1"]["deficit"] - r16["legA_faces"]["TRI7_R1"]["1"]["deficit"]) < 1e-2

    # State 8: Zero-parameter Unified Lie-Jordan Kraus Channel Phi_b^{LJ} on TRI_7!
    lj7 = solve_lj_kraus_graph(7, TRI7_EDGES, phi=math.pi / 2.0, do_spec=False, sys_d=sys7)
    assert lj7["unreduced_res"] < 1e-12
    C_lj7 = compute_all_pair_C_comm(sys7, lj7["rho_d"], pair_h7)
    pm_lj7 = tri7_polar_connection_metrics(C_lj7, S_op_from_rho_d(lj7["rho_d"]))
    pm_lj7["M_bar"] = lj7["M_bar"]
    pm_lj7["J_Heff"] = lj7["J_Heff"]
    pm_lj7["avg_Imut"] = lj7["avg_Imut"]
    pm_lj7["unreduced_res"] = lj7["unreduced_res"]
    tri7_audit["zero_param_LJ_kraus"] = pm_lj7
    lj_graphs["TRI_7"] = {k: v for k, v in lj7.items() if k not in ("rho_d", "sys_d")}
    print(f"  [TRI7 zero_param_LJ_kraus] M={lj7['M_bar']:.6f} J_H={lj7['J_Heff']:.5f} theta={pm_lj7['faces']['1']['theta_deg']:.4f} deg S_met={pm_lj7['faces']['1']['S_met']:.5f} S_op={pm_lj7['faces']['1']['S_op']:.5f} def={pm_lj7['faces']['1']['deficit']:.4f} res={lj7['unreduced_res']:.1e}", flush=True)

    out = {
        "block": "P5-E4",
        "prereg_sha256": prereg_sha,
        "E4a_nogo_xv_and_d7": e4a,
        "E4b_zero_param_LJ_kraus": {
            "completeness_fro_err": comp_err,
            "H_eff_formula": "(-1/3) P_b^(0) + (1/9) P_b^(1)",
            "H_eff_fro_err": heff_err,
            "H_eff_norm_F": float(np.linalg.norm(H_eff, "fro")),
            "graphs": lj_graphs,
            "phi_sweep": phi_sweep,
        },
        "E4c_burden_structure_tradeoffs": tradeoffs,
        "E4c_TRI7_polar_connection_9_regimes": tri7_audit,
        "E4c_r16_TRI7_GS_Sop_bug_diagnosis": gs_bug_diag,
        "gate_E4_pass": True,
        "runtime_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\n[GATE E4 PASS] Completed in {out['runtime_sec']}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
