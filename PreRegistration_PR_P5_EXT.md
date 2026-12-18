# Pre-Registration `PR-P5-EXT` — Part I Final Algebraic Closure & Paper V (Revision v2.1) Extension

**Series:** *The Theory of Reconciliation* — Part I: *Algebraic Reconciliation*  
**Target Venue:** Paper V (Revision v2.1) + Paper V Companion Proof Note (`paper5_ext_proofs.pdf`)  
**Author:** Philip D. Efiong (ORCID: `0009-0001-8613-7969`)  
**Status:** **LOCKED PRIOR TO EXECUTION** (2026-12-18; zero `PR-P5-EXT` execution outputs generated prior to lock SHA-256)  
**No-Retrofit Guarantee:** Published Paper I (`10.5281/zenodo.24982546`), Paper II (`10.5281/zenodo.25139844`), Paper III (`10.5281/zenodo.25290741`), verified Paper IV (`v1.0.0`, DOI pending Zenodo `.zip` recovery, parameterized via `\PaperIVDOI`), immutable `part1-v2.0-seal @ 1a0c7d3`, `artifacts- @ d482627`, and `Rcf-document @ 505d269` remain 100% untouched.

---

## 1. Objective & Honest Classification Standard

Part I (*Algebraic Reconciliation*, Papers I–V) closes every remaining finite-dimensional and exact algebraic open target across Papers I–V so that **zero algebraic debts remain owed at the close of Part I**, handing off strictly genuine continuum, thermodynamic ($N \ge 11$), and dynamical operating-point targets to Part II (*Continuum Reconciliation*, Papers VI–VII).

To uphold strict No-Retrofit and anti-overclaiming discipline, every target is classified by its exact mathematical type before execution:
- **Algebraic / Finite-$N$ Targets (Executed in `P5-E1`–`P5-E6`):** Closed via exact $\mathbb{Q}$/analytical proofs (`E4`) or exact machine-precision finite-$N$ solvers (`E3`).
- **Selection Principles (Declared, not derived):** Choosing vacuum-silence (`H_sand`), $\Theta$-compatibility (`H_curr`), or canonical imaginary phase $\phi = \pi/2$ ($\Phi_b^{\mathrm{LJ}}$) is stated explicitly as a selection principle atop `E4` existence and obstruction theorems (`No-Gos IX–XV`).
- **Dynamical / Continuum Targets (Fenced cleanly at `E2`/`E0` for Part II):** Physical $r/\gamma$ operating point, asynchronous causal-set dynamics replacing global $t$, continuum `U3`/`U4` field equations, `T-3` smooth 3-manifold & large-$N$ $\mathrm{SO}(3)$ isotropy, `U1-sig` macroscopic Lorentz boosts (`Sense-B`), thermodynamic $N \ge 11$ asymptotics ($\lambda_\infty$ vs $\tfrac{1}{2}\Delta_{\mathrm{AKLT}}$), `O-EXP`/`O-CAP` finite-$N$ exclusivity, durable macroscopic records, and `U5-physical` dark-sector phenomenology.

All terminology follows Paper II–IV Binding Bridges: `r8.5` metric split ($g_{\mathrm{cov}}$ internal single-site covariance metric vs. $S = D\Gamma D$ Spatial Scaling Metric), Vocabulary Bridge A9 (burden $\hat{M}_G$ is a link-disagreement measure and per-bond budget balance $M_b = W_b + J_b$, never a fluid; $K_G = \ker\hat{M}_G$ is the zero-burden configuration set; *"the past"* is a completed irreversible occurrence ordering, not a spatial location), Paper V A7 terminology (*Canonical Polar Connection* and *discrete loop closure defect*), and inline dynamical jump-counting Fano definitions.

---

## 2. Pre-Registered Execution Blocks (`P5-E1` – `P5-E6`)

### Block `P5-E1` — Paper II Theorem A Item 3: Exact `E4` Geodesic Completeness & Boundary Characterization
**Target Closed:** Paper II Theorem A Item 3 (`E2-open` per Decision D4) $\longrightarrow$ **`E4`**.  
**Mathematical Claims to Certify:**
1. **Infinite $g_{\mathrm{cov}}$-distance to the entire singular-covariance boundary $\{\det C(\rho) = 0\}$:** Setting $A := C^{-1/2}\dot{C}C^{-1/2}$ yields $\operatorname{Tr}(C^{-1}\dot{C}C^{-1}\dot{C}) = \|A\|_F^2$ and $\tfrac{d}{dt}\ln\det C = \operatorname{Tr}(A)$. By Cauchy–Schwarz ($|\operatorname{Tr}(A)| \le \sqrt{3}\|A\|_F$) and $2\dot{m}^T C^{-1}\dot{m} \ge 0$, every $C^1$ curve $\gamma:[0,1)\to\mathcal{M}_{\mathrm{full}}$ with $\det C(\gamma(t)) \to 0^+$ satisfies
   $$L_{g_{\mathrm{cov}}}(\gamma) \;\ge\; \frac{1}{\sqrt{3}}\bigl|\ln\det C(\gamma(t)) - \ln\det C(\gamma(0))\bigr| \;\longrightarrow\; +\infty.$$
2. **Strict finite-length incompleteness at the state-positivity boundary $\{\det\rho = 0,\; \det C(\rho) > 0\}$ (including generic pure states!):**
   - Rank-2 boundary ray $\rho(p) = (1-p)\tfrac{\mathbb{I}_3}{3} + p\,\mathrm{diag}(\tfrac{1}{2}, 0, \tfrac{1}{2})$ ($\det\rho(1) = 0$, $\det C = \tfrac{1}{4} > 0$): exact metric element $g_{pp}(p) = \tfrac{2}{(4-p)^2} + \tfrac{1}{(2+p)^2}$ and exact finite geodesic-upper-bound length $L_{\mathrm{r2}} = \int_0^1 \sqrt{g_{pp}(p)}\,dp = 0.577217938893 < \infty$.
   - Pure-state boundary ray to $|\psi_*\rangle = \cos(\tfrac{\pi}{8})|x\rangle + \mathrm{i}\sin(\tfrac{\pi}{8})|y\rangle$: exact $m = (0,0,\tfrac{1}{\sqrt{2}})$, $C = \mathrm{diag}(\sin^2\tfrac{\pi}{8}, \cos^2\tfrac{\pi}{8}, \tfrac{1}{2})$, $\det C = \tfrac{1}{16} > 0$ (proved to be the global maximum of $\det C$ over all pure spin-1 states via exact symbolic/numerical optimization over $\mathbb{CP}^2$), with finite length $L_{\mathrm{pure}} = 2.062130056160 < \infty$.
   - Contrast with singular-covariance pure states ($|0\rangle, |+1\rangle$, $\det C = 0$, infinite distance).
- **Gate `E1` Pass Criteria:** Exact symbolic SymPy proof of the Cauchy–Schwarz identity, `0/500` random-curve violations, integral match `< 1e-13`, global pure-state $\max\det C = 1/16$ verified to `< 1e-12`.

---

### Block `P5-E2` — Close Paper V `P5-C5.4` ($C_8$ `CONE-UNIFIED` Hardware Gate + $C_{10}, C_{12}$ Secular Dispersion)
**Target Closed:** Paper V technical open row `P5-C5.4` ($C_8$ hardware gate).  
**Protocols:**
1. **`P5-E2a` (Exact $(S^z, k)$ Secular Acoustic $J=0$ + Optical $J=1$ Dispersion on $C_4, C_6, C_8, C_{10}, C_{12}$):**
   - Diagonalize $H_{\mathrm{XXX}}$ in exact translation-momentum blocks ($m = 0 \dots L/2$, $k = 2\pi m / L$) across $S^z = 0$ (ground state $E_0$ & lowest excited $J=0$ acoustic states) and $S^z = 1$ (lowest $J=1$ optical triplon band $E_1(k)$), computing exact secular frequencies $\omega(k)/r = E(k) - E_0$ and exact secular `cov3` damping rates $\Gamma_{\mathrm{sec}}(k) = \tfrac{1}{2}(\langle E(k)|\hat{M}_L|E(k)\rangle + \langle E_0|\hat{M}_L|E_0\rangle)$.
   - Anchor lock: verify $C_4$ and $C_6$ against `r14_cone_results.json` ($r=10$ Arnoldi values within expected $O(r^{-2})$ secular gap `< 1%`).
   - Extract: Haldane-gap minimum at $k = \pi$, $q$-vs-$\omega$ dispersion around $k = \pi$ and $k = 0$, optical/acoustic $v_{\mathrm{ph}}$ split, damping ratio $\Gamma_{\mathrm{sec}}(k)/\omega(k)$ at $r = 1$, and $\omega^2$-affine in $q^2 = (2\sin(k/2))^2$ residuals across $C_4, C_6, C_8, C_{10}, C_{12}$.
2. **`P5-E2b` (Finite-$r$ Exact Sparse `SU(2) × C_8` Momentum-$K$ Liouvillian Spectroscopy on $C_8$):**
   - Construct exact `SU(2)` commutant translation operator $\mathcal{T}$ on periodic rings $C_4, C_6, C_8$, verify exact reproduction of `r14_cone_results.json` on $C_4$ (`sector_dim = 18` at $m=1$) and $C_6$ (`sector_dim = 676` at $m=1$) to `< 1e-10` at $r = 0, 1, 10$, then execute exact sparse Arnoldi (`eigs`) on $C_8$ (`total dim_comm = 227,475`, momentum-$K$ `sector_dim ≈ 28,434`) across $m = 1, 2, 3, 4$ at $r = 0, 1, 10$ to close `P5-C5.4` directly at finite $r$!
- **Gate `E2` Pass Criteria:** Exact $C_4, C_6$ lock to `r14_cone_results.json` (`< 1e-10` finite-$r$ acoustic, `< 1%` $r=10$ secular optical), converged Lanczos/Arnoldi eigenresiduals `< 1e-10` through $C_{12}$ (secular) and $C_8$ (finite-$r$ acoustic), honest reporting of $\Gamma/\omega$ and $\omega^2$-affine residuals.

---

### Block `P5-E3` — Close Paper V `P5-C5.7` ($N = 7$ Partial & $N = 8$ Full 3-Axis Kernel Arms)
**Target Closed:** Paper V technical open row `P5-C5.7` ($N \ge 7$ 3-axis kernel arm, validated by `P5-C4.4` A1 SVD).  
**Protocols (Exact `r16b` convention: per-axis $H_{\mathrm{XXX}}$ drive $r = 1$ on within-axis bonds, cross-couplings $H_{\mathrm{vtx}} = g\,h(u_{AB}, v_{AB}) + g\,h(u_{BC}, v_{BC})$, grid $g \in \{10^{-1}, 10^{-2}, 10^{-3}\}$ plus $g = 0$ reference):**
1. **Anchor Controls:** Reproduce Paper V `Leg D` (`chain_N4 ⊕ chain_N2`, $N=6$, $K^*/g \to -0.6989$, $M_B = O(g^2)$) and `Leg G` (`chain_N2^3`, $N=6$, $M_{A,B,C} = O(g^2)$) to `< 1e-8`.
2. **Arm `E3-1` ($N = 7$ Partial 3-Axis, Paper V §8 declared topology):** `chain_N3 (0,1,2) ⊕ chain_N2 (3,4) ⊕ chain_N2 (5,6)`, $H_{\mathrm{vtx}} = g\,h(2,3) + g\,h(4,5)$ (`dim_comm = 30,537`).
3. **Arm `E3-2` ($N = 7$ Symmetric Partial 3-Axis):** `chain_N2 (0,1) ⊕ chain_N3 (2,3,4) ⊕ chain_N2 (5,6)`, $H_{\mathrm{vtx}} = g\,h(1,2) + g\,h(4,5)$ (`dim_comm = 30,537`, exact $A \leftrightarrow C$ symmetry check `P4`).
4. **Arm `E3-3` ($N = 8$ Full 3-Axis, Paper V §8 declared $N_{\mathrm{full}} = 8$):** `chain_N3 (0,1,2) ⊕ chain_N3 (3,4,5) ⊕ chain_N2 (6,7)`, $H_{\mathrm{vtx}} = g\,h(2,3) + g\,h(5,6)$ (`dim_comm = 227,475`, exact sparse `SU(2)` commutant GMRES; tests non-singular $A$-$B$ direct kernel $K^*_{AB}(g)$, $B$-$C$ direct kernel $K^*_{BC}(g)$, second-order $K^*_{AC}(g)$, and burdens $M_A, M_B, M_C$).
- **Blind Adjudication:** Measure exact log-log slopes of $K^*_{AB}, K^*_{BC}, K^*_{AC}$ and $M_A, M_B, M_C$ (and $I_{\mathrm{mut}}$) over $g \in \{10^{-1}, 10^{-2}, 10^{-3}\}$, reporting confirmation or refutation of `P1` ($O(g)$ direct kernel), `P2` ($O(g^2)$ second-order kernel), and `P3` ($O(g^2)$ Zeno burden) verbatim.
- **Gate `E3` Pass Criteria:** Exact `Leg D` anchor lock, unreduced stationarity residual `< 1e-11` for all `g > 0` solves on $N = 7$ and $N = 8$, exact `A <-> C` symmetry `< 1e-11` on `E3-2`.

---

### Block `P5-E4` — Unified Lie–Jordan Closure (`No-Go XV` `E4`, Zero-Parameter Kraus Channel $\Phi_b^{\mathrm{LJ}}$, Burden–Structure Tradeoff, & Driven `TRI_7` Polar Connection)
**Target Closed:** Resolves why every continuous-time linear GKSL drive carries a declared $r/\gamma$, characterizes the zero-parameter unified Lie–Jordan Kraus channel, quantifies the Burden–Structure optimization tradeoff, and separates genuine `TRI_7` geometric back-action from global-heating artifacts (`14.52° → 3.00°`, `15.04×` deficit).
1. **`P5-E4a` (`No-Go XV` — GKSL Lie–Jordan Scale-Decoupling Theorem & Defect D7 Single-Bond Boost Wall, `E4`):**
   - Exact algebraic + numerical proof that in any trace-preserving Markovian generator $\mathcal{L}(\rho) = -\mathrm{i}[H,\rho] + \sum_\alpha (L_\alpha\rho L_\alpha^\dagger - \tfrac{1}{2}\{L_\alpha^\dagger L_\alpha, \rho\})$, $\mathcal{L}^\dagger(\mathbb{I}) = 0$ constrains only the Hermitian (Jordan) anticommutator while Choi positivity $P_\perp J(\mathcal{L}) P_\perp \succeq 0$ constrains only $\{L_\alpha\}$, leaving $H \mapsto rH$ completely unconstrained for all $r \in \mathbb{R}$.
   - Exact single-bond `cov3` spin-correlation transfer matrix $T_{\mathrm{cov3}}$ confirming $\det T_{\mathrm{cov3}} = -1/3$ contraction (Defect D7 Finite-Cell Boost Wall: no single-bond trace-preserving `cov3` step induces a unimodular $\det = +1$ boost directly on local link correlations).
2. **`P5-E4b` (Zero-Parameter Unified Lie–Jordan Kraus Channel $\Phi_b^{\mathrm{LJ}}$, `E4`/`E3`):**
   - Exact algebraic proof of CPTP completeness ($K_{b,0}^{\mathrm{LJ}} = P_b^{(0)} - \mathrm{i}P_b^{(1)}$, $K_{b,q} = L_{b,q}^{\mathrm{cov3}}$), exact canonical GKS effective Hamiltonian $H_{\mathrm{eff}}(\Phi_b^{\mathrm{LJ}} - I) = -\tfrac{1}{3}P_b^{(0)} + \tfrac{1}{9}P_b^{(1)}$ ($\|H_{\mathrm{eff}}\|_F = \tfrac{2}{3\sqrt{3}}$), exact $N=3$ dark singlet invariance, and exact NESS/chirality/spectroscopy across `chain_N3`, `chain_N4`, `ring_C4`, `star_z3_N4`, `K_4`, `house_N5`, `star_N4+tail(1)`, and `TRI_7`, plus $\phi \in [0, \pi]$ phase scan $K_{b,0}(\phi) = P_b^{(0)} + e^{-\mathrm{i}\phi}P_b^{(1)}$ (honestly disclosing canonical $\phi = \pi/2$ choice, extra $P_b^{(0)}\leftrightarrow P_b^{(1)}$ dephasing, and non-silence on $K_4$).
3. **`P5-E4c` (Burden–Structure Tradeoff & Driven `TRI_7` Canonical Polar Connection Audit):**
   - Tabulate $(\bar{M}, W, J, \bar{I}_{\mathrm{mut}}, \bar{M}\bar{I}_{\mathrm{mut}}, J\bar{I}_{\mathrm{mut}}, J/(r\bar{M}))$ across $r \in [0, 15]$ on `chain_N4`, `star_z3_N4`, and `house_N5` across `global_H_XXX`, `global_H_land`, `global_H_curr`, `H_sand_native`, `H_sand_XXX` (documenting interior peak on `H_curr` vs secular-pinch survival on `H_XXX` and burden cooling on `H_sand_native`).
   - Compute Paper V's exact **`TRI_7` Canonical Polar Connection** ($S = D\Gamma D$, $E(v)$, $R_b = \polar(E(v)P_{\pi_b}E(u)^{-1})$, $\theta_{\mathrm{LC}}$, $S_{\mathrm{met}}$, $S_{\mathrm{op}}$, and Levi-Civita deficit) across 8 states: static GS, `pure_H0`, `global_H_XXX` ($r=1$), `global_H_land` ($r=1$), `global_Lam_loc` ($r=1$), `global_H_curr` ($r=1$), `H_sand_native` ($r=1$), `H_sand_XXX` ($r=1$), and zero-parameter $\Phi_b^{\mathrm{LJ}}$!
- **Gate `E4` Pass Criteria:** Exact `No-Go XV` & `D7` residuals `< 1e-14`; exact `TRI_7` GS (`14.52°`, `3.71%` deficit) & `r=1 H_XXX` (`3.00°`, `15.04×` deficit) lock to `r16_p5p4b_results.json`; all NESS residuals `< 1e-13`.

---

### Block `P5-E5` — Dynamic $z \le 3$ Growth Selection (`LAT-2 S2` Rule `R5`) & Universal `E4` Polar-Connection Cohomology Theorem
**Targets Closed:** `LAT-2 S2` dynamic $z_{\max} \le 3$ rule `R5 = min-ΔM̄_G` and universal `E4` generalization of Paper V's `r16b` polar connection conformal invariance and $\mathbb{Z}_2$ coboundary classification.
1. **`P5-E5a` (`LAT-2 S2` Rule `R5 = min-ΔM̄_G` Fixed-Edge-Addition Tests):**
   - Starting from 3 seed cells with existing $z = 3$ hubs (`star_z3_N4` $N=4 \to 5$, `house_N5` $N=5 \to 6$, `corner_wedge_5v` $N=5 \to 6$), compare $\Delta\bar{M}_G$ for attaching one new leaf edge to a $z \le 2$ vertex (preserving $z_{\max} = 3$) versus attaching to an existing $z = 3$ hub (creating $z_{\max} = 4$), across 5 dynamical regimes: static floor $\lambda_0$, `pure_H0`, `global_H_XXX` ($r=1$), `H_sand_native` ($r=1$), and zero-parameter $\Phi_b^{\mathrm{LJ}}$. (Also test internal loop-closing edge addition on `star_z3_N4` and `house_N5`.) Blind adjudication of whether $\min\Delta\bar{M}_G$ uniformly selects $z_{\max} \le 3$!
2. **`P5-E5b` (`E4` Universal Polar-Connection Conformal Invariance & $H_1(\mathcal{K}; \mathbb{Z}_2)$ Coboundary Theorem):**
   - Exact algebraic proof + numerical certification:
     (i) Vertex-wise positive conformal invariance $\polar(c_v E(v)P_{\pi_b}(c_u E(u))^{-1}) = \polar(E(v)P_{\pi_b}E(u)^{-1})$ across random $c_v \in (0.1, 10)$ (`err < 1e-15`);
     (ii) Exact $\mathbb{Z}_2$ cohomology theorem: $\omega_b := \sgn\det(M_b) \in C^1(\mathcal{K}; \mathbb{Z}_2)$ is removable by vertex reflections $E(v) \mapsto E(v)\mathrm{diag}(-1,1,1)$ if and only if $\prod_{b\in\gamma}\omega_b = +1$ on every cycle $\gamma$ generating $H_1(\mathcal{K}; \mathbb{Z}_2)$, verified explicitly on both $H_1 = 0$ disks (`TRI_7`, `corner_wedge_5v`, constructing the explicit vertex-reflection gauge making $\det M_b > 0$ on 100% of bonds!) AND a minimal $H_1 = \mathbb{Z}_2$ non-contractible 6-vertex triangular-prism cylinder (showing trivial holonomy is removable while nontrivial holonomy $\det H_{\gamma_{\mathrm{nc}}} = -1$ is an exact unremovable topological obstruction!).
- **Gate `E5` Pass Criteria:** All NESS residuals `< 1e-13`, conformal invariance `< 1e-15`, explicit gauge removal yields `100% det(M_b) > 0` on `TRI_7` & `corner_wedge_5v` with `0.0` change to all face holonomies, exact `H_1 != 0` obstruction witness certified.

---

### Block `P5-E6` — Clean-Room Retirement of Paper V's `UNPUSHED-ARCHIVED` Gap & Algebraic-Asymptotic Honesty Probe
**Target Closed:** Retires Paper V's two-tier `UNPUSHED-ARCHIVED` dependency for all normative `E4`/`E3` claims so `theory-of-reconciliation-paper5/verify_all.py` runs 100% offline from first principles, and performs an explicit algebraic-asymptotic honesty probe on $\kappa_{\mathrm{past}}$ and $\lambda_\infty$ (without forcing false closure).
1. **`P5-E6a` (Clean-Room Self-Containment Suite):** Zero-import first-principles Python certification of:
   - `T-IDENT` 61/61 constitutive burden tensor identities & `15 = (9+2) ⊕ (3+1)` / $3_{(+,-)}$ linear identity (`P5-C2.1`–`C2.3`),
   - `EXIT-B-UNIMODULAR` tip control (`P5-C2.4`) on `chain_P5` & `chain_P6`,
   - Clean-room Canonical Polar Connection & `r15` `C3`/`C4` shift fence on `TRI_7` and `corner_wedge_5v` (`P5-C5.1`–`C5.6`),
   - Clean-room A1 SVD (`P5-C4.4`), `R-1` $\Tr\hat{W}_G \equiv 0$, and `R-6` halo-stretch / bridge-contract inversion (`P5-C6.1a`, `P5-C6.2`),
   - Cross-check all 97 macros in `paper5/numbers.tex` against the 16 committed archival JSONs.
2. **`P5-E6b` (Algebraic-Asymptotic Honesty Probe on $\kappa_{\mathrm{past}}$ and $\lambda_\infty$):**
   - Explicitly test whether exact $\chi=2$ AKLT transfer-matrix / Paper I Theorem 8 extension-tier (`1, 2/3, 1/3`) compression yields a closed-form algebraic expression for $\kappa_{\mathrm{past}} \approx 1/2$ or $\lambda_\infty$, or whether operator entanglement strictly couples higher-$\chi$ sectors (confirming honestly that both remain large-$N$/continuum `E2`/`E3` targets for Part II Paper VI).
- **Gate `E6` Pass Criteria:** 100% numerical agreement with Paper V's committed JSONs (`ident_membership_cert.json`, `p53_tip_ctrl.json`, `r16_p5p4b_results.json`, `r16b_a1_svd_verify.json`, `r16b_triaxis_results.json`), zero unpushed sandbox imports, honest disposition of `E6b`.

---

## 3. Execution Plan & Provenance

All six blocks run on pure CPU (`float64`/`complex128` + exact SymPy) with scripts in `scratch/pr_p5_ext_*.py` writing full machine outputs `scratch/pr_p5_ext_e{1..6}_results.json` stamped with this document's SHA-256 lock hash. After verifying all 6 gates, results will be integrated into **Paper V (Revision v2.1)** + **Paper V Companion Proof Note (`paper5_ext_proofs.pdf`)** with Paper IV's DOI parameterized as `\PaperIVDOI` pending Zenodo `.zip` recovery.
