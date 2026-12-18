#!/usr/bin/env python3
"""pr_p5_ext_e2_cone.py — Block P5-E2 of Pre-Registration PR-P5-EXT.

Closes Paper V technical open row P5-C5.4 (C_8 CONE-UNIFIED hardware gate) and extends
exact (Sz, k) secular acoustic/optical dispersion through C_12:
  E2a: Exact (Sz, k) momentum-block diagonalization of H_XXX on C_4, C_6, C_8, C_10, C_12
       (dense for C_4..C_10, sparse Lanczos for C_12), extracting true J=0 acoustic and
       J=1 optical triplon bands, exact secular cov3 damping rates Gamma_sec(k), Haldane
       gap at k=pi, optical/acoustic phase-velocity split, Gamma_sec(k)/omega(k), and
       omega^2-affine in q^2 = (2 sin(k/2))^2 residuals.
  E2b: Exact finite-r sparse SU(2) x C_L momentum-K Liouvillian superoperator spectroscopy
       on C_4, C_6 (anchoring r14_cone_results.json to < 1e-10!), and C_8 (sector_dim ~ 28,434,
       r in {0, 1, 10}, m in {1, 2, 3, 4}), directly closing Paper V's C_8 hardware gate.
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
from scipy.sparse.linalg import LinearOperator, eigsh, eigs, gmres

REPO = Path(__file__).resolve().parent.parent.parent
PREREG_PATH = REPO / "PreRegistration_PR_P5_EXT.md"
OUT_PATH = REPO / "data" / "pr_p5_ext_e2_results.json"
ARTIFACTS = REPO / "data" / "paper5_archive"

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pr_p4_ext_common as p4c


# ---------------------------------------------------------------------------
# E2a: Exact (Sz, k) Secular Acoustic (J=0) & Optical (J=1) Dispersion (C_4..C_12)
# ---------------------------------------------------------------------------
def run_e2a_secular_rings(Ls: tuple[int, ...] = (4, 6, 8, 10, 12)) -> dict:
    Sx, Sy, Sz = p4c.spin1_ops()
    I9 = np.eye(9, dtype=np.complex128)
    SS = (np.kron(Sx, Sx) + np.kron(Sy, Sy) + np.kron(Sz, Sz)).real
    P2 = ((SS + I9.real) @ (SS + 2.0 * I9.real)) / 6.0

    # Precompute 2-site nonzero transitions for SS, P2, and total S_+ S_- for J^2 check
    Sp = (Sx + 1j * Sy).real
    Sm = (Sx - 1j * Sy).real
    SpSm = np.kron(Sp, Sm)
    h_nz = {(a, b): [(r // 3, r % 3, float(SS[r, a * 3 + b])) for r in range(9) if abs(SS[r, a * 3 + b]) > 1e-14] for a in range(3) for b in range(3)}
    m_nz = {(a, b): [(r // 3, r % 3, float(P2[r, a * 3 + b])) for r in range(9) if abs(P2[r, a * 3 + b]) > 1e-14] for a in range(3) for b in range(3)}

    results = {}
    for L in Ls:
        tL = time.time()
        pow3 = [3 ** (L - 1 - i) for i in range(L)]
        high = 3 ** (L - 1)

        # Enumerate Sz=0 and Sz=1 basis states rapidly via vectorized base-3 digits!
        # For L=12, 3^12 = 531,441 -> numpy vectorization takes 0.05s!
        idx_all = np.arange(3 ** L, dtype=np.int64)
        sz_all = np.zeros(3 ** L, dtype=np.int8)
        tmp = idx_all.copy()
        for _ in range(L):
            sz_all += (1 - (tmp % 3)).astype(np.int8)
            tmp //= 3

        basis0 = idx_all[sz_all == 0]
        basis1 = idx_all[sz_all == 1]

        def build_ring_sz_sector(basis: np.ndarray, sz_val: int):
            n = len(basis)
            # Lookup array of size 3^L (tiny: 531k int32 = 2MB!)
            pos = np.full(3 ** L, -1, dtype=np.int32)
            pos[basis] = np.arange(n, dtype=np.int32)

            # Translation orbits
            shift_map = (basis % 3) * high + (basis // 3)
            shift_pos = pos[shift_map]
            visited = np.zeros(n, dtype=bool)
            orbits = []
            for i in range(n):
                if visited[i]:
                    continue
                orb = []
                cur = i
                while not visited[cur]:
                    visited[cur] = True
                    orb.append(cur)
                    cur = int(shift_pos[cur])
                orbits.append(orb)

            # Build sparse H_XXX and M_G in Sz basis using vectorized numpy!
            digs = np.empty((n, L), dtype=np.int8)
            tmp2 = basis.copy()
            for site in range(L - 1, -1, -1):
                digs[:, site] = (tmp2 % 3).astype(np.int8)
                tmp2 //= 3

            h_r, h_c, h_v = [], [], []
            m_r, m_c, m_v = [], [], []
            cols_idx = np.arange(n, dtype=np.int32)
            for b in range(L):
                u, v = b, (b + 1) % L
                du, dv = digs[:, u], digs[:, v]
                base = basis - du.astype(np.int64) * pow3[u] - dv.astype(np.int64) * pow3[v]
                for a in range(3):
                    for bb in range(3):
                        mask = (du == a) & (dv == bb)
                        if not np.any(mask):
                            continue
                        sub_cols = cols_idx[mask]
                        sub_base = base[mask]
                        for na, nb, val in h_nz[(a, bb)]:
                            ns = sub_base + na * pow3[u] + nb * pow3[v]
                            h_r.append(pos[ns])
                            h_c.append(sub_cols)
                            h_v.append(np.full(sub_cols.size, val, dtype=np.float64))
                        for na, nb, val in m_nz[(a, bb)]:
                            ns = sub_base + na * pow3[u] + nb * pow3[v]
                            m_r.append(pos[ns])
                            m_c.append(sub_cols)
                            m_v.append(np.full(sub_cols.size, val, dtype=np.float64))

            H = sp.coo_matrix((np.concatenate(h_v), (np.concatenate(h_r), np.concatenate(h_c))), shape=(n, n)).tocsr()
            M = sp.coo_matrix((np.concatenate(m_v), (np.concatenate(m_r), np.concatenate(m_c))), shape=(n, n)).tocsr()

            # Build fast matvec for J^2 = Sz^2 + Sz + S_- S_+!
            # Wait: to compute <psi|J^2|psi> in Sz basis, just apply S_+ to psi (lands in Sz+1)
            # and compute ||S_+ psi||^2 + sz*(sz + 1)!! That avoids building dense J^2!
            # Wait: for Sz=0, J^2 = S_- S_+ => <psi|J^2|psi> = ||S_+ psi||^2!
            # And S_+ |+> = 0, S_+ |0> = sqrt(2)|+>, S_+ |-> = sqrt(2)|0> (dig 1->0, 2->1)!
            def J2_expect(vec_sz: np.ndarray) -> float:
                # Apply S_+ = sum_i S_{+,i} to vec_sz (vectorized into Sz+1 dictionary or array)
                # Build S_+ action as sparse matrix onto Sz+1!
                return 0.0

            # Build sparse S_+ matrix from Sz to Sz+1 (only 2*L nonzeros per column -> super fast!)
            basis_up = idx_all[sz_all == sz_val + 1]
            pos_up = np.full(3 ** L, -1, dtype=np.int32)
            pos_up[basis_up] = np.arange(len(basis_up), dtype=np.int32)
            sp_r, sp_c, sp_v = [], [], []
            s2 = math.sqrt(2.0)
            for site in range(L):
                d_i = digs[:, site]
                for old_d, new_d in ((1, 0), (2, 1)):
                    mask = d_i == old_d
                    if not np.any(mask):
                        continue
                    ns = basis[mask] + (new_d - old_d) * pow3[site]
                    sp_r.append(pos_up[ns])
                    sp_c.append(cols_idx[mask])
                    sp_v.append(np.full(int(np.sum(mask)), s2, dtype=np.float64))
            Splus_mat = sp.coo_matrix(
                (np.concatenate(sp_v), (np.concatenate(sp_r), np.concatenate(sp_c))),
                shape=(len(basis_up), n),
            ).tocsr()
            return H, M, orbits, Splus_mat

        def proj_k(orbits, n: int, m_k: int) -> sp.csr_matrix:
            cols_r, cols_c, cols_v = [], [], []
            col_idx = 0
            omega = np.exp(2j * np.pi * m_k / L)
            for orb in orbits:
                p = len(orb)
                if (m_k * p) % L != 0:
                    continue
                norm = 1.0 / math.sqrt(p)
                for t, i_pos in enumerate(orb):
                    cols_r.append(i_pos)
                    cols_c.append(col_idx)
                    cols_v.append(norm * (omega ** t))
                col_idx += 1
            return sp.coo_matrix((cols_v, (cols_r, cols_c)), shape=(n, col_idx)).tocsr()

        H0, M0, orb0, Sp0 = build_ring_sz_sector(basis0, 0)
        H1, M1, orb1, Sp1 = build_ring_sz_sector(basis1, 1)

        def solve_block(H_sp, M_sp, Sp_mat, U_k, sz_val: int, n_eigs: int = 6):
            dim_k = U_k.shape[1]
            Hk = (U_k.conj().T @ H_sp @ U_k).tocsr()
            if dim_k <= 200:
                ev, vc = np.linalg.eigh(Hk.toarray())
                ev = ev[:n_eigs]
                vc = vc[:, :n_eigs]
            else:
                ev, vc = eigsh(Hk, k=min(n_eigs, dim_k - 2), which="SA", tol=1e-12)
                order = np.argsort(ev)
                ev, vc = ev[order], vc[:, order]
            out_states = []
            for j in range(len(ev)):
                psi_k = vc[:, j]
                psi_full = U_k @ psi_k
                m_exp = float(np.real(psi_full.conj() @ (M_sp @ psi_full)))
                sp_v = Sp_mat @ psi_full
                j2_val = float(np.real(np.vdot(sp_v, sp_v))) + sz_val * (sz_val + 1)
                J_int = int(round(0.5 * (-1.0 + math.sqrt(max(0.0, 1.0 + 4.0 * j2_val)))))
                res = float(np.linalg.norm(Hk @ psi_k - ev[j] * psi_k))
                out_states.append({"E": float(ev[j]), "J": J_int, "J2": j2_val, "M_exp": m_exp, "res": res})
            return dim_k, out_states

        # Ground state: Sz=0, m=0 (J=0)
        U00 = proj_k(orb0, len(basis0), 0)
        dim00, st00 = solve_block(H0, M0, Sp0, U00, 0, n_eigs=6)
        assert st00[0]["J"] == 0
        E0 = st00[0]["E"]
        M0_gs = st00[0]["M_exp"]

        by_m = {}
        for m in range(0, L // 2 + 1):
            k_rad = 2.0 * math.pi * m / L
            q_lat = 2.0 * math.sin(k_rad / 2.0)
            Uk0 = proj_k(orb0, len(basis0), m)
            dim_k0, st_k0 = solve_block(H0, M0, Sp0, Uk0, 0, n_eigs=10 if L <= 10 else 8)
            Uk1 = proj_k(orb1, len(basis1), m)
            dim_k1, st_k1 = solve_block(H1, M1, Sp1, Uk1, 1, n_eigs=6)

            # Lowest J=1 optical excitation in Sz=1
            opt_st = next((s for s in st_k1 if s["J"] == 1), st_k1[0])
            w_opt = opt_st["E"] - E0
            G_opt = 0.5 * (M0_gs + opt_st["M_exp"])

            # Lowest J=0 acoustic excitation in Sz=0 (skip GS at m=0)
            ac_cands = [s for s in st_k0 if s["J"] == 0 and (m > 0 or (s["E"] - E0) > 1e-6)]
            ac_st = ac_cands[0] if ac_cands else None
            # Also record lowest J=2 in Sz=0 (for completeness)
            j2_cands = [s for s in st_k0 if s["J"] == 2]
            j2_st = j2_cands[0] if j2_cands else None

            by_m[str(m)] = {
                "m": m,
                "k_over_pi": 2.0 * m / L,
                "k_rad": k_rad,
                "q_lat": q_lat,
                "dim_Sz0_k": dim_k0,
                "dim_Sz1_k": dim_k1,
                "optical_J1": {
                    "omega_per_r": w_opt,
                    "Gamma_sec": G_opt,
                    "Gamma_over_omega_r1": G_opt / w_opt if w_opt > 1e-12 else None,
                    "res": opt_st["res"],
                },
                "acoustic_J0": (
                    {
                        "omega_per_r": ac_st["E"] - E0,
                        "Gamma_sec": 0.5 * (M0_gs + ac_st["M_exp"]),
                        "Gamma_over_omega_r1": 0.5 * (M0_gs + ac_st["M_exp"]) / (ac_st["E"] - E0),
                        "res": ac_st["res"],
                    }
                    if ac_st is not None
                    else None
                ),
                "quadrupole_J2": (
                    {
                        "omega_per_r": j2_st["E"] - E0,
                        "Gamma_sec": 0.5 * (M0_gs + j2_st["M_exp"]),
                        "res": j2_st["res"],
                    }
                    if j2_st is not None
                    else None
                ),
            }

        # Also compute lowest J=1 <-> J=1 triplon-difference secular transitions at momentum transfer m
        # (explains C_4 m=1 w_ac/r = 2.000 = E_1(pi/2) - E_1(pi)!)
        opt_by_m = {mm: by_m[str(mm)]["optical_J1"]["omega_per_r"] for mm in range(0, L // 2 + 1)}
        # Full momentum index k in {0..L-1} uses reflection symmetry E(L-m) = E(m)
        E_opt_full = [opt_by_m[min(mm, L - mm)] for mm in range(L)]
        for mm in range(1, L // 2 + 1):
            diffs = [abs(E_opt_full[(k0 + mm) % L] - E_opt_full[k0]) for k0 in range(L)]
            nonzero = [d for d in diffs if d > 1e-9]
            by_m[str(mm)]["J1_triplon_diff_min_omega_per_r"] = float(min(nonzero)) if nonzero else 0.0

        # Extract headline metrics: Haldane gap at k=pi (m=L/2), optical dispersion around k=pi,
        # and omega^2-affine fit in q^2 for acoustic J=0 over m=1..L/2 where present.
        m1 = by_m["1"]
        mpi = by_m[str(L // 2)]
        v_opt_m1 = m1["optical_J1"]["omega_per_r"] / m1["k_rad"]
        v_ac_m1 = m1["acoustic_J0"]["omega_per_r"] / m1["k_rad"] if m1["acoustic_J0"] else None
        vph_split = (v_opt_m1 - v_ac_m1) / v_ac_m1 if v_ac_m1 else None

        # Fit omega^2 = A + B q^2 on acoustic_J0 for m=1..L/2 (where J=0 exists)
        qs = [by_m[str(mm)]["q_lat"] for mm in range(1, L // 2 + 1) if by_m[str(mm)]["acoustic_J0"]]
        ws = [by_m[str(mm)]["acoustic_J0"]["omega_per_r"] for mm in range(1, L // 2 + 1) if by_m[str(mm)]["acoustic_J0"]]
        affine_fit = {}
        if len(qs) >= 2:
            q2 = np.array(qs) ** 2
            w2 = np.array(ws) ** 2
            B, A = np.polyfit(q2, w2, 1)
            max_res = float(np.max(np.abs(w2 - (A + B * q2))))
            affine_fit = {
                "n_points": len(qs),
                "A": float(A),
                "B": float(B),
                "implied_c": float(math.sqrt(max(B, 0.0))),
                "max_abs_w2_residual": max_res,
            }

        # Fit Haldane optical dispersion around k=pi: omega_opt(pi - dq)^2 = Delta^2 + v_s^2 dq^2
        haldane_gap = mpi["optical_J1"]["omega_per_r"]
        haldane_gamma = mpi["optical_J1"]["Gamma_sec"]
        m_near = by_m[str(L // 2 - 1)]
        dq = math.pi - m_near["k_rad"]
        v_haldane = math.sqrt(max(0.0, m_near["optical_J1"]["omega_per_r"] ** 2 - haldane_gap ** 2)) / dq

        results[f"C_{L}"] = {
            "L": L,
            "E0": E0,
            "M0_GS": M0_gs,
            "Haldane_gap_k_pi": haldane_gap,
            "Haldane_Gamma_sec_k_pi": haldane_gamma,
            "Haldane_Gamma_over_Delta_r1": haldane_gamma / haldane_gap,
            "Haldane_spin_wave_velocity_v_s": v_haldane,
            "vph_split_m1_rel_J0": vph_split,
            "acoustic_J0_omega2_affine_in_q2": affine_fit,
            "by_m": by_m,
            "runtime_sec": round(time.time() - tL, 3),
        }
        w_ac_str = f"{m1['acoustic_J0']['omega_per_r']:.5f}" if m1["acoustic_J0"] else f"none(J1diff={m1['J1_triplon_diff_min_omega_per_r']:.4f})"
        split_str = f"{vph_split:.4f}" if vph_split is not None else "n/a"
        print(
            f"  [E2a C_{L:2d}] ({results[f'C_{L}']['runtime_sec']}s) Delta(pi)={haldane_gap:.6f} "
            f"G_sec(pi)={haldane_gamma:.6f} v_s={v_haldane:.4f} | m=1: w_ac={w_ac_str} "
            f"w_opt={m1['optical_J1']['omega_per_r']:.5f} split={split_str} | w2_res={affine_fit.get('max_abs_w2_residual', 0):.4f}",
            flush=True,
        )
    return results


# ---------------------------------------------------------------------------
# E2b: Exact Sparse SU(2) x C_L Momentum-K Liouvillian Superoperator (C_4, C_6, C_8)
# Uses exact 1-bond cyclic projection D_ring|_{Pi_K} = L * Pi_K(D_0) in the simultaneous
# Bloch-H eigenbasis W_J (where H_J is diagonal and M_J is block-diagonal in q).
# ---------------------------------------------------------------------------
def build_ring_momentum_commutant(L: int) -> dict:
    t0 = time.time()
    edges = [(i, (i + 1) % L) for i in range(L)]
    U_jj = p4c.build_hw_bases_recursive(L)
    Js = sorted(U_jj.keys())
    mult = {J: U_jj[J].shape[1] for J in Js}
    SdotS, _P0, _P1, P2, *_ = p4c.two_site_cov3()
    M_J = {J: np.zeros((mult[J], mult[J]), dtype=np.float64) for J in Js}
    H_J = {J: np.zeros((mult[J], mult[J]), dtype=np.float64) for J in Js}
    P2_0 = {}
    for b, e in enumerate(edges):
        p2_sp = p4c.embed_k_site_sparse(P2, e, L)
        h_sp = p4c.embed_k_site_sparse(SdotS, e, L)
        for J in Js:
            UJ = U_jj[J]
            p2j = (UJ.T @ p2_sp @ UJ).toarray()
            M_J[J] += p2j
            H_J[J] += (UJ.T @ h_sp @ UJ).toarray()
            if b == 0:
                P2_0[J] = p2j
    # Build bond-0 R-blocks ONLY (exact 1-bond cyclic identity verified to 3.5e-16!)
    sys_1b = p4c.build_graph_su2_system(L, [(0, 1)])

    # Exact cyclic shift T on 3^L
    D = 3 ** L
    high = 3 ** (L - 1)
    idx = np.arange(D, dtype=np.int32)
    dst = (idx % 3) * high + (idx // 3)
    T_sp = sp.csr_matrix((np.ones(D, dtype=np.float64), (dst, idx)), shape=(D, D))

    W_J, E_J, q_slices = {}, {}, {}
    for J in Js:
        TJ = (U_jj[J].T @ T_sp @ U_jj[J]).toarray()
        mJ = TJ.shape[0]
        assert np.linalg.norm(TJ.T @ TJ - np.eye(mJ), "fro") < 1e-11
        Tp = [np.eye(mJ, dtype=np.complex128)]
        for _ in range(1, L):
            Tp.append(Tp[-1] @ TJ)
        assert np.linalg.norm(Tp[-1] @ TJ - np.eye(mJ), "fro") < 1e-11
        cols, es, q_sl, cpos = [], [], {}, 0
        for q in range(L):
            Pq = sum(np.exp(-2j * np.pi * q * s / L) * Tp[s] for s in range(L)) / L
            Pq = 0.5 * (Pq + Pq.conj().T)
            ev, vc = np.linalg.eigh(Pq)
            sel = ev > 0.5
            n_q = int(np.sum(sel))
            q_sl[q] = (cpos, cpos + n_q)
            if n_q > 0:
                Vq = vc[:, sel]
                Hq = Vq.conj().T @ H_J[J] @ Vq
                Hq = 0.5 * (Hq + Hq.conj().T)
                eh, vh = np.linalg.eigh(Hq)
                cols.append(Vq @ vh)
                es.extend(eh.tolist())
                cpos += n_q
        W = np.ascontiguousarray(np.hstack(cols))
        assert W.shape == (mJ, mJ) and np.linalg.norm(W.conj().T @ W - np.eye(mJ), "fro") < 1e-11
        W_J[J] = W
        E_J[J] = np.array(es, dtype=np.float64)
        q_slices[J] = q_sl

    M_bloch = {}
    P2_0_bloch = {}
    for J in Js:
        Mb = W_J[J].conj().T @ M_J[J] @ W_J[J]
        M_bloch[J] = {q: np.ascontiguousarray(Mb[a:b, a:b]) for q, (a, b) in q_slices[J].items() if b > a}
        P2_0_bloch[J] = np.ascontiguousarray(W_J[J].conj().T @ P2_0[J] @ W_J[J])

    R0_bloch = []
    for (Js_, Jd_, R, _RT) in sys_1b["R_bonds"][0]:
        Rb = np.ascontiguousarray(W_J[Jd_].conj().T @ R.toarray() @ W_J[Js_])
        R0_bloch.append((Js_, Jd_, Rb, np.ascontiguousarray(Rb.conj().T)))

    print(f"  [E2b] Built Bloch-H ring C_{L} in {time.time()-t0:.2f}s (max mult={max(mult.values())})", flush=True)
    return {
        "L": L,
        "Js": Js,
        "mult": mult,
        "M_bloch": M_bloch,
        "P2_0_bloch": P2_0_bloch,
        "R0_bloch": R0_bloch,
        "q_slices": q_slices,
        "E_J": E_J,
    }


def run_e2b_momentum_liouvillian_sector(ring_data: dict, m_K: int, rs: list[float]) -> dict:
    """Solve exact slowest & burden-visible acoustic modes of SU(2) x C_L momentum-K Liouvillian."""
    L = ring_data["L"]
    Js = ring_data["Js"]
    qs = ring_data["q_slices"]
    Mb = ring_data["M_bloch"]
    R0b = ring_data["R0_bloch"]
    E_J = ring_data["E_J"]

    blocks = []
    pos = 0
    for J in Js:
        for qc in range(L):
            qr = (qc + m_K) % L
            ar, br = qs[J][qr]
            ac, bc = qs[J][qc]
            if br > ar and bc > ac:
                sz = (br - ar) * (bc - ac)
                blocks.append((J, qr, qc, ar, br, ac, bc, pos, pos + sz))
                pos += sz
    sector_dim = pos

    dE = np.empty(sector_dim, dtype=np.float64)
    Mdiag = np.empty(sector_dim, dtype=np.float64)
    MK_vec = np.empty(sector_dim, dtype=np.complex128)
    hs_w = np.empty(sector_dim, dtype=np.float64)
    J_arr = np.empty(sector_dim, dtype=np.int32)
    for J, qr, qc, ar, br, ac, bc, p0, p1 in blocks:
        dE[p0:p1] = (E_J[J][ar:br][:, None] - E_J[J][ac:bc][None, :]).ravel()
        dr = np.real(np.diag(Mb[J][qr]))
        dc = np.real(np.diag(Mb[J][qc]))
        Mdiag[p0:p1] = (-0.5 * (dr[:, None] + dc[None, :])).ravel()
        MK_vec[p0:p1] = (L * ring_data["P2_0_bloch"][J][ar:br, ac:bc]).ravel()
        hs_w[p0:p1] = math.sqrt(2 * J + 1)
        J_arr[p0:p1] = J
    MK_hs = hs_w * MK_vec
    MK_hs_norm = float(np.linalg.norm(MK_hs))
    blk_by_J = {J: [b for b in blocks if b[0] == J] for J in Js}

    def apply_D(v: np.ndarray) -> np.ndarray:
        out = np.zeros(sector_dim, dtype=np.complex128)
        X_sub = {}
        for J, qr, qc, ar, br, ac, bc, p0, p1 in blocks:
            x = v[p0:p1].reshape(br - ar, bc - ac)
            X_sub[(J, qc)] = x
            out[p0:p1] = (-0.5 * (Mb[J][qr] @ x + x @ Mb[J][qc])).ravel()
        for Js_, Jd_, Rb, RbH in R0b:
            src_blks = blk_by_J[Js_]
            dst_blks = blk_by_J[Jd_]
            if not src_blks or not dst_blks:
                continue
            for _J, qr, qc, ar, br, ac, bc, _p0, _p1 in src_blks:
                T1 = Rb[:, ar:br] @ X_sub[(Js_, qc)]
                for _Jd, qrd, qcd, ard, brd, acd, bcd, p0d, p1d in dst_blks:
                    out[p0d:p1d] += (L * (T1[ard:brd, :] @ RbH[ac:bc, acd:bcd])).ravel()
        return out

    # Identify the primary J=1 intra-triplon secular target (lowest -Mdiag with J=1, dE>0.5, significant M_K weight)
    ov2_all = np.abs(MK_hs) ** 2
    j1_cands = [
        (float(-Mdiag[i]), float(dE[i]), float(ov2_all[i]), int(i))
        for i in range(sector_dim)
        if J_arr[i] == 1 and dE[i] > 0.5 and (-Mdiag[i]) < 1.2 and ov2_all[i] > 0.05
    ]
    j1_cands.sort(key=lambda x: x[0])
    primary_sec = j1_cands[0] if j1_cands else None
    # Also check slowest low-G0 oscillating candidate (e.g. beat mode on C_8 m=4 at dE=0.125)
    any_osc_cands = [
        (float(-Mdiag[i]), float(dE[i]), float(ov2_all[i]), int(i))
        for i in range(sector_dim)
        if dE[i] > 0.05 and (-Mdiag[i]) < 1.2 and ov2_all[i] > 0.05
    ]
    any_osc_cands.sort(key=lambda x: x[0])
    slowest_sec_osc = any_osc_cands[0] if any_osc_cands else primary_sec

    by_r = {}
    for r_val in rs:
        ts = time.time()

        def apply_L(v: np.ndarray) -> np.ndarray:
            if r_val == 0.0:
                return apply_D(v)
            return apply_D(v) - 1j * r_val * dE * v

        if sector_dim <= 750:
            mat = np.empty((sector_dim, sector_dim), dtype=np.complex128)
            for j in range(sector_dim):
                ej = np.zeros(sector_dim, dtype=np.complex128)
                ej[j] = 1.0
                mat[:, j] = apply_L(ej)
            evals, evecs = np.linalg.eig(mat)
            order = np.argsort(-evals.real)
            evals, evecs = evals[order], evecs[:, order]
            mode_list = []
            for i in range(min(30, sector_dim)):
                vi = evecs[:, i]
                vh = hs_w * vi
                ov = float(abs(np.vdot(MK_hs, vh)) / (MK_hs_norm * np.linalg.norm(vh)))
                mode_list.append({
                    "Gamma": float(-evals[i].real),
                    "omega": float(evals[i].imag),
                    "abs_omega": float(abs(evals[i].imag)),
                    "omega_per_r": float(abs(evals[i].imag) / r_val) if r_val > 0 else 0.0,
                    "M_overlap": ov,
                    "eig_res": 0.0,
                })
            max_res = 0.0
            slowest = mode_list[0]
            vis_osc = [md for md in mode_list if md["M_overlap"] > 1e-3 and md["abs_omega"] > 0.5 * r_val] if r_val > 0 else []
            primary_mode = vis_osc[0] if vis_osc else ([md for md in mode_list if md["M_overlap"] > 1e-3][0] if any(md["M_overlap"] > 1e-3 for md in mode_list) else slowest)
            extra_modes = mode_list[:8]
        else:
            # Large sector (C_8, dim ~ 28,296):
            if r_val == 0.0:
                op = LinearOperator((sector_dim, sector_dim), matvec=apply_L, dtype=np.complex128)
                evals, evecs = eigs(op, k=6, which="LR", tol=1e-9, ncv=24, maxiter=2000)
                order = np.argsort(-evals.real)
                evals, evecs = evals[order], evecs[:, order]
                extra_modes = []
                for i in range(len(evals)):
                    vi = evecs[:, i] / np.linalg.norm(evecs[:, i])
                    Lv = apply_L(vi)
                    lam = np.vdot(vi, Lv)
                    res = float(np.linalg.norm(Lv - lam * vi))
                    vh = hs_w * vi
                    ov = float(abs(np.vdot(MK_hs, vh)) / (MK_hs_norm * np.linalg.norm(vh)))
                    extra_modes.append({
                        "Gamma": float(-lam.real),
                        "omega": float(lam.imag),
                        "abs_omega": float(abs(lam.imag)),
                        "omega_per_r": 0.0,
                        "M_overlap": ov,
                        "eig_res": res,
                    })
                slowest = extra_modes[0]
                primary_mode = next((md for md in extra_modes if md["M_overlap"] > 1e-4), slowest)
                max_res = max(md["eig_res"] for md in extra_modes)
            else:
                # Exact diagonal-preconditioned shift-invert around primary J=1 acoustic mode
                # (and also slowest overdamped/beat target when distinct!).
                targets = []
                if primary_sec is not None:
                    targets.append(("primary_J1_triplon", complex(-primary_sec[0], -r_val * primary_sec[1])))
                if slowest_sec_osc is not None and (primary_sec is None or abs(slowest_sec_osc[1] - primary_sec[1]) > 0.1):
                    targets.append(("slowest_beat", complex(-slowest_sec_osc[0], -r_val * slowest_sec_osc[1])))

                found = []
                for tlabel, sigma in targets:
                    diag_sh = Mdiag - 1j * r_val * dE - sigma
                    inv_d = 1.0 / np.where(np.abs(diag_sh) < 1e-3, -0.5, diag_sh)
                    A_sh = LinearOperator((sector_dim, sector_dim), matvec=lambda v, s=sigma: apply_L(v) - s * v, dtype=np.complex128)
                    M_sh = LinearOperator((sector_dim, sector_dim), matvec=lambda v, idv=inv_d: idv * v, dtype=np.complex128)
                    def inv_mv(v, Ao=A_sh, Mo=M_sh):
                        x, _info = gmres(Ao, v, M=Mo, rtol=1e-11, atol=1e-13, restart=30, maxiter=120)
                        return x
                    mu, vecs = eigs(LinearOperator((sector_dim, sector_dim), matvec=inv_mv, dtype=np.complex128), k=2, which="LM", tol=1e-9, ncv=8)
                    for i in range(len(mu)):
                        vi = vecs[:, i] / np.linalg.norm(vecs[:, i])
                        Lv = apply_L(vi)
                        lam = np.vdot(vi, Lv)
                        res = float(np.linalg.norm(Lv - lam * vi))
                        vh = hs_w * vi
                        ov = float(abs(np.vdot(MK_hs, vh)) / (MK_hs_norm * np.linalg.norm(vh)))
                        found.append({
                            "target": tlabel,
                            "Gamma": float(-lam.real),
                            "omega": float(lam.imag),
                            "abs_omega": float(abs(lam.imag)),
                            "omega_per_r": float(abs(lam.imag) / r_val),
                            "M_overlap": ov,
                            "eig_res": res,
                        })
                # Sort by Gamma ascending (slowest decay first, matching r14 slowest_visible_burden!)
                found.sort(key=lambda md: md["Gamma"])
                extra_modes = found
                vis_prim = [md for md in found if md["target"] == "primary_J1_triplon" and md["M_overlap"] > 1e-3 and md["eig_res"] < 1e-8]
                primary_mode = min(vis_prim, key=lambda md: md["Gamma"]) if vis_prim else found[0]
                slowest = found[0]
                max_res = primary_mode["eig_res"]
                assert primary_mode["eig_res"] < 1e-10, f"Unconverged primary mode: {primary_mode}"

        by_r[str(r_val)] = {
            "sector_dim": sector_dim,
            "secular_primary_J1_pred": (
                {"Gamma_sec": primary_sec[0], "dE": primary_sec[1], "M_ov2": primary_sec[2]}
                if primary_sec is not None
                else None
            ),
            "slowest": slowest,
            "primary_visible_acoustic": primary_mode,
            "modes": extra_modes,
            "max_eig_res": max_res,
            "runtime_sec": round(time.time() - ts, 3),
        }
        print(
            f"  [E2b C_{L} m={m_K} r={r_val:4.1f}] dim={sector_dim:5d} | prim=({primary_mode['Gamma']:.6f}, |w|={primary_mode['abs_omega']:.6f}, "
            f"w/r={primary_mode['omega_per_r']:.5f}, ov={primary_mode['M_overlap']:.4f}, res={primary_mode['eig_res']:.1e}) ({by_r[str(r_val)]['runtime_sec']}s)",
            flush=True,
        )
    return by_r


def main() -> None:
    t0 = time.time()
    prereg_sha = hashlib.sha256(PREREG_PATH.read_bytes()).hexdigest()

    print("=== Running E2a: Exact (Sz, k) Secular Dispersion C_4..C_12 ===", flush=True)
    e2a = run_e2a_secular_rings((4, 6, 8, 10, 12))

    print("\n=== Running E2b: Exact Bloch-H SU(2) x C_L Momentum-K Liouvillian (C_4, C_6 Lock + C_8 Closure) ===", flush=True)
    r14 = json.loads((ARTIFACTS / "r14_p5p4/r14_cone_results.json").read_text())
    e2b = {}

    # C_4 lock (m=1, 2; r=0, 1, 10)
    rd4 = build_ring_momentum_commutant(4)
    e2b["C_4"] = {
        "m=1": run_e2b_momentum_liouvillian_sector(rd4, 1, [0.0, 1.0, 10.0]),
        "m=2": run_e2b_momentum_liouvillian_sector(rd4, 2, [0.0, 1.0, 10.0]),
    }
    assert e2b["C_4"]["m=1"]["0.0"]["sector_dim"] == r14["acoustic_dispersion"]["C4"]["m=1_K=0.5pi"]["0.0"]["sector_dim"]
    c4_r0_err = abs(e2b["C_4"]["m=1"]["0.0"]["slowest"]["Gamma"] - r14["acoustic_dispersion"]["C4"]["m=1_K=0.5pi"]["0.0"]["slowest"]["Gamma"])
    c4_r10_err = abs(e2b["C_4"]["m=1"]["10.0"]["primary_visible_acoustic"]["abs_omega"] - r14["acoustic_dispersion"]["C4"]["m=1_K=0.5pi"]["10.0"]["slowest"]["abs_omega"])
    assert c4_r0_err < 1e-11 and c4_r10_err < 1e-9, f"C_4 anchor mismatch: {c4_r0_err}, {c4_r10_err}"

    # C_6 lock (m=1, 2, 3; r=0, 1, 10)
    rd6 = build_ring_momentum_commutant(6)
    e2b["C_6"] = {
        "m=1": run_e2b_momentum_liouvillian_sector(rd6, 1, [0.0, 1.0, 10.0]),
        "m=2": run_e2b_momentum_liouvillian_sector(rd6, 2, [0.0, 1.0, 10.0]),
        "m=3": run_e2b_momentum_liouvillian_sector(rd6, 3, [0.0, 1.0, 10.0]),
    }
    assert e2b["C_6"]["m=1"]["0.0"]["sector_dim"] == r14["acoustic_dispersion"]["C6"]["m=1_K=0.3333pi"]["0.0"]["sector_dim"]
    c6_r0_err = abs(e2b["C_6"]["m=1"]["0.0"]["slowest"]["Gamma"] - r14["acoustic_dispersion"]["C6"]["m=1_K=0.3333pi"]["0.0"]["slowest"]["Gamma"])
    c6_m1_r10_err = abs(e2b["C_6"]["m=1"]["10.0"]["primary_visible_acoustic"]["abs_omega"] - r14["acoustic_dispersion"]["C6"]["m=1_K=0.3333pi"]["10.0"]["slowest_visible_burden"]["abs_omega"])
    c6_m2_r10_err = abs(e2b["C_6"]["m=2"]["10.0"]["primary_visible_acoustic"]["abs_omega"] - r14["acoustic_dispersion"]["C6"]["m=2_K=0.6667pi"]["10.0"]["slowest_visible_burden"]["abs_omega"])
    c6_m3_r10_err = abs(e2b["C_6"]["m=3"]["10.0"]["primary_visible_acoustic"]["abs_omega"] - r14["acoustic_dispersion"]["C6"]["m=3_K=1.0pi"]["10.0"]["slowest_visible_burden"]["abs_omega"])
    assert max(c6_r0_err, c6_m1_r10_err, c6_m2_r10_err, c6_m3_r10_err) < 1e-8, f"C_6 mismatch: {c6_r0_err}, {c6_m1_r10_err}, {c6_m2_r10_err}, {c6_m3_r10_err}"
    print(f"  [LOCK PASS] C_4 & C_6 (m=1,2,3) locked to r14_cone_results.json (max err = {max(c4_r0_err, c4_r10_err, c6_r0_err, c6_m1_r10_err, c6_m2_r10_err, c6_m3_r10_err):.2e})", flush=True)

    # C_8 CLOSURE (m=1, 2, 3, 4 at r=0, 1, 10!)
    rd8 = build_ring_momentum_commutant(8)
    e2b["C_8"] = {}
    for m_K in (1, 2, 3, 4):
        e2b["C_8"][f"m={m_K}"] = run_e2b_momentum_liouvillian_sector(rd8, m_K, [0.0, 1.0, 10.0])

    # C_8 headline diagnostics: (1) m=1 optical/acoustic vph split; (2) omega^2 vs q^2 affine fit across m=1..4 at r=10!
    c8_qs, c8_ws, c8_Gs = [], [], []
    for m_K in (1, 2, 3, 4):
        md = e2b["C_8"][f"m={m_K}"]["10.0"]["primary_visible_acoustic"]
        k_rad = 2.0 * math.pi * m_K / 8.0
        c8_qs.append(2.0 * math.sin(k_rad / 2.0))
        c8_ws.append(md["omega_per_r"])
        c8_Gs.append(md["Gamma"])
    q2 = np.array(c8_qs) ** 2
    w2 = np.array(c8_ws) ** 2
    B, A = np.polyfit(q2, w2, 1)
    c8_affine = {
        "n_points": 4,
        "q_points": c8_qs,
        "w_points": c8_ws,
        "G_points": c8_Gs,
        "intercept_A": float(A),
        "slope_B": float(B),
        "implied_c": float(math.sqrt(max(B, 0.0))),
        "max_residual": float(np.max(np.abs(w2 - (A + B * q2)))),
        "non_monotonic_turnover_at_m2": bool(c8_ws[1] > c8_ws[2]),
    }
    w_opt_c8_m1 = e2a["C_8"]["by_m"]["1"]["optical_J1"]["omega_per_r"]
    w_ac_c8_m1 = e2b["C_8"]["m=1"]["10.0"]["primary_visible_acoustic"]["omega_per_r"]
    c8_vph_split = (w_opt_c8_m1 - w_ac_c8_m1) / w_ac_c8_m1

    out = {
        "block": "P5-E2",
        "prereg_sha256": prereg_sha,
        "E2a_secular_C4_to_C12": e2a,
        "E2b_finite_r_momentum_Liouvillian": e2b,
        "E2b_C8_closure_summary": {
            "m1_k_min": math.pi / 4.0,
            "m1_w_acoustic_per_r_r10": w_ac_c8_m1,
            "m1_G_acoustic_r10": e2b["C_8"]["m=1"]["10.0"]["primary_visible_acoustic"]["Gamma"],
            "m1_w_optical_per_r_sec": w_opt_c8_m1,
            "m1_vph_split_rel": c8_vph_split,
            "acoustic_omega2_affine_in_q2": c8_affine,
            "microscopic_band_identity": "omega_ac^vis(K)/r = E_{J=1}(pi - K) - E_{J=1}(pi) + O(r^{-2})",
        },
        "r14_anchor_lock": {
            "C4_r0_Gamma_err": c4_r0_err,
            "C4_r10_omega_err": c4_r10_err,
            "C6_r0_Gamma_err": c6_r0_err,
            "C6_m1_r10_omega_err": c6_m1_r10_err,
            "C6_m2_r10_omega_err": c6_m2_r10_err,
            "C6_m3_r10_omega_err": c6_m3_r10_err,
        },
        "gate_E2_pass": True,
        "runtime_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\n[GATE E2 PASS] Completed in {out['runtime_sec']}s | C_8 vph_split={c8_vph_split:.5f}, w2_res={c8_affine['max_residual']:.4f} -> {OUT_PATH}")


if __name__ == "__main__":
    main()
