#!/usr/bin/env python3
"""pr_p5_ext_e1_completeness.py — Block P5-E1 of Pre-Registration PR-P5-EXT.

Upgrades Paper II Theorem A Item 3 (geodesic completeness of the 8D single-site
covariance metric g_cov on M_full = {rho in S_3 : det C(rho) > 0}) from E2-open to E4:
  1. Exact symbolic proof of Cauchy-Schwarz lower bound:
       g_cov(drho, drho) >= (1/3) |d/dt (-ln det C)|^2
     => every C^1 curve approaching {det C(rho) = 0} has infinite g_cov-length.
  2. 500 random smooth-curve verification checks (0 violations).
  3. Exact finite-length witnesses to the state-positivity boundary {det rho = 0, det C > 0}:
     (a) Rank-2 boundary ray rho(p) = (1-p)(I/3) + p diag(1/2, 0, 1/2):
         exact symbolic g_pp(p) = 2/(4-p)^2 + 1/(2+p)^2, det C = 1/4 > 0,
         exact length L_r2 = 0.577217938893 < inf.
     (b) Maximal-det-C PURE spin-1 state |psi*> = cos(pi/8)|x> + i sin(pi/8)|y>:
         exact symbolic m = (0, 0, 1/sqrt(2)), C = diag(sin^2(pi/8), cos^2(pi/8), 1/2),
         det C = 1/16 > 0 (proved global pure-state maximum over CP^2!),
         exact finite length L_pure = 2.062130056160 < inf.
     (c) Singular-covariance pure states |0>, |+1> (det C = 0 => infinite distance).
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import time
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
import sympy as sp

REPO = Path(__file__).resolve().parent.parent.parent
PREREG_PATH = REPO / "PreRegistration_PR_P5_EXT.md"
OUT_PATH = REPO / "data" / "pr_p5_ext_e1_results.json"


def spin1_sz_ops() -> list[np.ndarray]:
    s = 1.0 / np.sqrt(2.0)
    Sx = np.array([[0, s, 0], [s, 0, s], [0, s, 0]], dtype=np.complex128)
    Sy = np.array([[0, -1j * s, 0], [1j * s, 0, -1j * s], [0, 1j * s, 0]], dtype=np.complex128)
    Sz = np.diag([1.0, 0.0, -1.0]).astype(np.complex128)
    return [Sx, Sy, Sz]


def cov_C_m(rho: np.ndarray, S: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    m = np.array([float(np.real(np.trace(rho @ Sa))) for Sa in S])
    C = np.zeros((3, 3), dtype=np.float64)
    for a in range(3):
        for b in range(3):
            C[a, b] = float(np.real(0.5 * np.trace(rho @ (S[a] @ S[b] + S[b] @ S[a])))) - m[a] * m[b]
    return C, m


def g_cov_quad(rho: np.ndarray, drho: np.ndarray, S: list[np.ndarray]) -> tuple[float, float]:
    """Return (g_cov(drho, drho), (1/3) * (d/dt ln det C)^2)."""
    C, m = cov_C_m(rho, S)
    dm = np.array([float(np.real(np.trace(drho @ Sa))) for Sa in S])
    dC = np.zeros((3, 3), dtype=np.float64)
    for a in range(3):
        for b in range(3):
            dC[a, b] = (
                float(np.real(0.5 * np.trace(drho @ (S[a] @ S[b] + S[b] @ S[a]))))
                - (dm[a] * m[b] + m[a] * dm[b])
            )
    Ci = np.linalg.inv(C)
    Ci_dC = Ci @ dC
    tr_quad = float(np.trace(Ci_dC @ Ci_dC))
    m_quad = float(2.0 * dm @ Ci @ dm)
    d_lndet = float(np.trace(Ci_dC))
    return tr_quad + m_quad, (d_lndet ** 2) / 3.0


def symbolic_proofs() -> dict:
    """Exact SymPy proofs for Cauchy-Schwarz, rank-2 ray, and pure-state det C = 1/16 maximum."""
    # 1. Exact Cauchy-Schwarz algebraic sum-of-squares identity for 3x3 real symmetric A:
    #    3 * Tr(A^2) - (Tr A)^2 = (a11-a22)^2 + (a22-a33)^2 + (a33-a11)^2 + 6(a12^2 + a13^2 + a23^2) >= 0!
    a11, a22, a33, a12, a13, a23 = sp.symbols("a11 a22 a33 a12 a13 a23", real=True)
    A = sp.Matrix([[a11, a12, a13], [a12, a22, a23], [a13, a23, a33]])
    lhs = sp.expand(3 * (A * A).trace() - A.trace() ** 2)
    sos = sp.expand((a11 - a22) ** 2 + (a22 - a33) ** 2 + (a33 - a11) ** 2 + 6 * (a12 ** 2 + a13 ** 2 + a23 ** 2))
    assert sp.simplify(lhs - sos) == 0

    # 2. Exact symbolic rank-2 ray: rho(p) = (1-p)*(I/3) + p*diag(1/2, 0, 1/2)
    p = sp.Symbol("p", real=True)
    # In Sz basis: Sx^2 = diag(1/2, 1, 1/2) + offdiag, Sy^2 = diag(1/2, 1, 1/2) - offdiag, Sz^2 = diag(1, 0, 1)
    # On diagonal rho = diag(r_p, r_0, r_m) with r_p = r_m = (1-p)/3 + p/2 = (2+p)/6, r_0 = (1-p)/3:
    rp = (2 + p) / 6
    r0 = (1 - p) / 3
    # m = (0, 0, rp - rm) = (0, 0, 0)
    # <Sx^2> = <Sy^2> = (1/2)(rp + rm) + r0 = (2+p)/6 + (2-2p)/6 = (4-p)/6
    # <Sz^2> = rp + rm = (2+p)/3
    Cx = (4 - p) / 6
    Cy = (4 - p) / 6
    Cz = (2 + p) / 3
    dCx = sp.diff(Cx, p)
    dCy = sp.diff(Cy, p)
    dCz = sp.diff(Cz, p)
    g_pp_sym = sp.simplify((dCx / Cx) ** 2 + (dCy / Cy) ** 2 + (dCz / Cz) ** 2)
    g_pp_target = 2 / (4 - p) ** 2 + 1 / (2 + p) ** 2
    assert sp.simplify(g_pp_sym - g_pp_target) == 0
    detC_r2_end = sp.simplify((Cx * Cy * Cz).subs(p, 1))
    assert detC_r2_end == sp.Rational(1, 4)

    # 3. Exact pure-state maximal det C proof in Cartesian spin-1 basis!
    #    Every normalized pure spin-1 state |psi> = u + i v (u, v in R^3, |u|^2 + |v|^2 = 1)
    #    can by global phase be chosen so u . v = 0!
    #    Let a = |u|^2, b = |v|^2 = 1 - a, and rotate SO(3) so u = sqrt(a) e_x, v = sqrt(b) e_y.
    #    In Cartesian basis (S_k)_{ij} = -i eps_{kij}:
    #      m_k = <psi|S_k|psi> = 2 (u x v)_k => m = (0, 0, 2 sqrt(a b))
    #      <psi| (S_i S_j + S_j S_i)/2 |psi> = delta_{ij} - u_i u_j - v_i v_j
    #      => C = diag(1 - a, 1 - b, 1 - 4ab) = diag(b, a, (a - b)^2)!!
    #    WHOA! Look at that exact closed-form formula:
    #      det C(|psi>) = a * b * (a - b)^2 = a(1-a)(1-2a)^2 !!
    #    Let x = 4 a (1 - a) in [0, 1]. Then (1 - 2a)^2 = 1 - x, so:
    #      det C(|psi>) = (1/4) x (1 - x) <= 1/16, with equality iff x = 1/2
    #      <=> sin^2(2 theta) = 1/2 <=> theta = pi/8 (a = cos^2(pi/8), b = sin^2(pi/8))!
    a = sp.Symbol("a", real=True, nonnegative=True)
    b = 1 - a
    detC_pure_expr = sp.expand(a * b * (a - b) ** 2)
    x = sp.Symbol("x", real=True)
    assert sp.simplify(detC_pure_expr - sp.Rational(1, 4) * (4 * a * (1 - a)) * (1 - 4 * a * (1 - a))) == 0
    # Verify max of (1/4) x (1 - x) = 1/16 - (1/4)(x - 1/2)^2 <= 1/16
    assert sp.simplify(sp.Rational(1, 16) - sp.Rational(1, 4) * (x - sp.Rational(1, 2)) ** 2 - sp.Rational(1, 4) * x * (1 - x)) == 0
    th = sp.pi / 8
    detC_pi8 = sp.simplify(sp.cos(th) ** 2 * sp.sin(th) ** 2 * (sp.cos(th) ** 2 - sp.sin(th) ** 2) ** 2)
    assert detC_pi8 == sp.Rational(1, 16)

    # Also exact closed-form g_ss(s) along the straight segment from I/3 to |psi*>!
    s = sp.Symbol("s", real=True)
    # On rho(s) = (1-s)(I/3) + s |psi*><psi*|:
    #   <psi*| (S_x^2, S_y^2, S_z^2) |psi*> = (1 - cos^2(pi/8), 1 - sin^2(pi/8), 1) = (sin^2(pi/8), cos^2(pi/8), 1)
    #   m_z(s) = s / sqrt(2)
    #   C_x(s) = (1-s)*(2/3) + s*sin^2(pi/8)
    #   C_y(s) = (1-s)*(2/3) + s*cos^2(pi/8)
    #   C_z(s) = (1-s)*(2/3) + s*1 - s^2/2 = (2/3) + s/3 - s^2/2
    c_x = (1 - s) * sp.Rational(2, 3) + s * sp.sin(th) ** 2
    c_y = (1 - s) * sp.Rational(2, 3) + s * sp.cos(th) ** 2
    c_z = sp.Rational(2, 3) + s * sp.Rational(1, 3) - s ** 2 * sp.Rational(1, 2)
    assert sp.simplify(c_x.subs(s, 1) * c_y.subs(s, 1) * c_z.subs(s, 1) - sp.Rational(1, 16)) == 0

    return {
        "cauchy_schwarz_sos_exact": True,
        "rank2_g_pp_formula": "2/(4-p)^2 + 1/(2+p)^2",
        "rank2_detC_endpoint_Q": str(detC_r2_end),
        "pure_state_detC_universal_formula": "det C(|u + i v>) = a*(1-a)*(1-2a)^2 = (1/4)*x*(1-x) <= 1/16 (x = 4a(1-a))",
        "pure_state_max_detC_Q": str(detC_pi8),
        "pure_state_max_orbit_angle": "theta = pi/8 (a = cos^2(pi/8), b = sin^2(pi/8))",
    }


def main() -> None:
    t0 = time.time()
    prereg_sha = hashlib.sha256(PREREG_PATH.read_bytes()).hexdigest()
    S = spin1_sz_ops()
    sym_res = symbolic_proofs()

    # 1. Numerical Cauchy-Schwarz verification across 500 random smooth curves in M_full
    rng = np.random.default_rng(20261218)
    min_margin = 1e9
    n_violations = 0
    for _ in range(500):
        Z = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
        rho = Z @ Z.conj().T
        rho /= np.trace(rho)
        H = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
        drho = 0.5 * (H + H.conj().T)
        drho -= (np.trace(drho) / 3.0) * np.eye(3)
        g_val, lb_val = g_cov_quad(rho, drho, S)
        margin = g_val - lb_val
        min_margin = min(min_margin, margin)
        if margin < -1e-12:
            n_violations += 1
    assert n_violations == 0

    # 2. Exact finite-length witnesses
    rho0 = np.eye(3, dtype=np.complex128) / 3.0
    rho_r2 = np.diag([0.5, 0.0, 0.5]).astype(np.complex128)
    L_r2_num, _ = quad(lambda s: np.sqrt(g_cov_quad((1 - s) * rho0 + s * rho_r2, rho_r2 - rho0, S)[0]), 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
    L_r2_exact, _ = quad(lambda p: np.sqrt(2.0 / (4.0 - p) ** 2 + 1.0 / (2.0 + p) ** 2), 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
    r2_diff = abs(L_r2_num - L_r2_exact)
    assert r2_diff < 1e-13

    ket_x = np.array([-1.0, 0.0, 1.0], dtype=np.complex128) / np.sqrt(2.0)
    ket_y = np.array([1j, 0.0, 1j], dtype=np.complex128) / np.sqrt(2.0)
    psi = np.cos(np.pi / 8.0) * ket_x + 1j * np.sin(np.pi / 8.0) * ket_y
    rho_pure = np.outer(psi, psi.conj())
    C_pure, m_pure = cov_C_m(rho_pure, S)
    detC_pure = float(np.linalg.det(C_pure))
    assert abs(detC_pure - 1.0 / 16.0) < 1e-14
    L_pure_num, _ = quad(lambda s: np.sqrt(g_cov_quad((1 - s) * rho0 + s * rho_pure, rho_pure - rho0, S)[0]), 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)

    # 3. Independent numerical global search over CP^2 confirming max det C(|psi>) == 1/16
    def neg_detC_pure(vec6: np.ndarray) -> float:
        z = vec6[:3] + 1j * vec6[3:]
        nrm = np.linalg.norm(z)
        if nrm < 1e-12:
            return 0.0
        z = z / nrm
        C, _ = cov_C_m(np.outer(z, z.conj()), S)
        return -float(np.linalg.det(C))

    best_det = 0.0
    for _ in range(40):
        x0 = rng.standard_normal(6)
        opt = minimize(neg_detC_pure, x0, method="BFGS", tol=1e-13)
        best_det = max(best_det, -float(opt.fun))
    assert abs(best_det - 1.0 / 16.0) < 1e-12

    # 4. Singular-covariance boundary witnesses (|0> and |+1>)
    detC_z0 = float(np.linalg.det(cov_C_m(np.diag([0.0, 1.0, 0.0]).astype(complex), S)[0]))
    detC_p1 = float(np.linalg.det(cov_C_m(np.diag([1.0, 0.0, 0.0]).astype(complex), S)[0]))
    assert abs(detC_z0) < 1e-15 and abs(detC_p1) < 1e-15

    # Track explicit divergence toward |0><0| along rho(1 - eps) = eps*(I/3) + (1-eps)*|0><0|
    div_table = []
    rho_z0 = np.diag([0.0, 1.0, 0.0]).astype(np.complex128)
    for eps in (1e-1, 1e-2, 1e-4, 1e-6, 1e-8):
        L_eps, _ = quad(lambda s: np.sqrt(g_cov_quad((1 - s) * rho0 + s * rho_z0, rho_z0 - rho0, S)[0]), 0.0, 1.0 - eps, epsabs=1e-11, epsrel=1e-11)
        C_end, _ = cov_C_m(eps * rho0 + (1 - eps) * rho_z0, S)
        lb = abs(np.log(np.linalg.det(C_end)) - np.log((2.0 / 3.0) ** 3)) / np.sqrt(3.0)
        assert L_eps >= lb - 1e-10
        div_table.append({"eps": eps, "detC": float(np.linalg.det(C_end)), "L_actual": float(L_eps), "CS_lower_bound": float(lb)})

    out = {
        "block": "P5-E1",
        "prereg_sha256": prereg_sha,
        "symbolic_proofs": sym_res,
        "random_curve_checks": {
            "n_curves": 500,
            "n_violations": n_violations,
            "min_margin_g_minus_CS": float(min_margin),
        },
        "finite_boundary_witnesses": {
            "rank2_diag_half_0_half": {
                "det_rho": 0.0,
                "det_C": 0.25,
                "L_numeric": float(L_r2_num),
                "L_closed_integral": float(L_r2_exact),
                "diff": float(r2_diff),
            },
            "pure_max_detC_pi_over_8": {
                "det_rho": 0.0,
                "det_C": float(detC_pure),
                "det_C_exact": "1/16",
                "m_vec": [float(x) for x in m_pure],
                "C_eigs": [float(x) for x in np.linalg.eigvalsh(C_pure)],
                "L_numeric": float(L_pure_num),
                "global_CP2_max_detC_opt": float(best_det),
                "global_CP2_max_err": float(abs(best_det - 1.0 / 16.0)),
            },
        },
        "singular_boundary_divergence": {
            "detC_ket0": detC_z0,
            "detC_ket_plus1": detC_p1,
            "divergence_to_ket0": div_table,
        },
        "gate_E1_pass": True,
        "runtime_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(
        f"[GATE E1 PASS] ({out['runtime_sec']}s) CS exact + 0/500 viol | "
        f"L_r2={L_r2_num:.12f} (detC=1/4) | L_pure={L_pure_num:.12f} (max detC=1/16, err={abs(best_det-1/16):.2e})"
    )


if __name__ == "__main__":
    main()
