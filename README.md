# The Theory of Reconciliation — Part I: Algebraic Reconciliation

## Paper V: Canonical Polar Connection, Slot Discipline, and the Boundary of the Relational Programme (Revision v2.1)

**Author:** Philip D. Efiong  
**ORCID:** [0009-0001-8613-7969](https://orcid.org/0009-0001-8613-7969)  
**Zenodo Preprint DOI:** [10.5281/zenodo.25394331](https://doi.org/10.5281/zenodo.25394331)  
**Series Continuity:**
- Paper I: [10.5281/zenodo.24982546](https://doi.org/10.5281/zenodo.24982546) ([theory-of-reconciliation-paper1](https://github.com/philip7378/theory-of-reconciliation-paper1))
- Paper II (Rev. v2.1 + `PR-G`): [10.5281/zenodo.25139844](https://doi.org/10.5281/zenodo.25139844) ([theory-of-reconciliation-paper2](https://github.com/philip7378/theory-of-reconciliation-paper2))
- Paper III (Rev. v2.1 + `PR-P3-EXT`): [10.5281/zenodo.25290741](https://doi.org/10.5281/zenodo.25290741) ([theory-of-reconciliation-paper3](https://github.com/philip7378/theory-of-reconciliation-paper3))
- Paper IV (Rev. v2.1 + `PR-P4-EXT`): [10.5281/zenodo.25370521](https://doi.org/10.5281/zenodo.25370521) ([theory-of-reconciliation-paper4](https://github.com/philip7378/theory-of-reconciliation-paper4))
- **Paper V (Rev. v2.1 + `PR-P5-EXT`):** [10.5281/zenodo.25394331](https://doi.org/10.5281/zenodo.25394331) *(this repository; closes Part I)*

**Release note (v1.0.1):** pre-upload editorial and typographic polish across `manuscript/` and `companion/` (0 overfull boxes, 0 `hyperref` warnings, 0 clipped words; unchanged 19 pp. / 11 pp. and unchanged certified JSONs): fixes Paper IV anchor pointer (`Table 4 -> §5.3`), Companion Table reference (`Table A1 -> Paper V Table 7`), `P5-E6b` mode degeneracy wording (`9 active modes, 8 distinct decay rates including a 2-fold pair at Gamma = 7/12`), `97` locked baseline vs. `99/99` Rev. v2.1 macro provenance, agreement-shear `Sigma_agr` vs. bond-stress divergence `sigma_e` notation, `H^1(K; Z_2)` / `H_1(K; Z_2)` duality, Papers I–IV scope wording in Companion, and three raw backticks in Paper V Correction 12 prose.

---

### Contents

| Path | Description |
|---|---|
| `manuscript/main.pdf` | Compiled **Paper V (Revision v2.1)** manuscript (19 pp., 99/99 provenance-tagged macros, 0 LaTeX/hyperref warnings, 0 overfulls) |
| `manuscript/*.tex`, `manuscript/generate_numbers.py` | Full LaTeX sources (`main.tex`, `sec1`–`sec4`, `numbers.tex`, `numbers_manifest.json`) and offline macro generator |
| `companion/paper5_ext_proofs.pdf` | Compiled **Companion Proof Note** (11 pp., 0 LaTeX/hyperref warnings, 0 overfulls): complete pure-CPU `PR-P5-EXT` verification dossier (`P5-E1`–`P5-E6`) |
| `companion/paper5_ext_proofs.tex` | Full LaTeX source of the Companion Proof Note |
| `PreRegistration_PR_P5_EXT.md` | Locked `PR-P5-EXT` pre-registration (`SHA-256: 909e766bcc7c7282d22b08ee5be5bbc179ae3d1e1b5d98630f7df6bb09247bae`) |
| `SERIES_MAP_V3.md` | Active Part I / Part II series map |
| `data/paper5_archive/` | All 16 archival JSON certificates behind the Paper V macros (`r10_6`, `r11_lat2`, `r14_p5p4`, `r15_metric3`, `r16_p5p4b`, `r16b_triaxis`, `download`) |
| `data/pr_p5_ext_e{1..6}_results.json` | All 6 certified pure-CPU `PR-P5-EXT` JSON archives (`GATE E1…E6: PASS`) |
| `proofs/verify_paper5_core.py` | Live `E4` clean-room checks (T-IDENT 61/61, Two-Channel Link EoS, EXIT-B tip control, `R-1` `Tr W_G = 0`, `R-6` halo stretches, `P5-C4.4` A1 SVD, Adjudication Correction #13) + 16-JSON SHA-256 and 99-macro audit |
| `proofs/verify_pr_p5_ext.py` | `PR-P5-EXT` SHA-256 ledger & 6/6 blind gates + live first-principles checks for blocks `P5-E1`–`P5-E6` |
| `proofs/full_runs/` | Portable, self-contained pure-CPU generator scripts (`pr_p4_ext_common.py`, `pr_p5_ext_e{1..6}_*.py`) |
| `verify_all.py` | Top-level standalone offline verification runner (zero external repository dependencies, 0-byte git diff) |

---

### Quick Offline Verification

```bash
pip install -r requirements.txt
python3 verify_all.py
```

Both suites execute completely offline on pure CPU (under 30 seconds on two cores) with zero sibling repositories and leave a 0-byte `git diff`. The heavy runs (`C_8` hardware gate, `N = 8` 3-axis arm with `dim = 227,475`, full `TRI_7` 9-regime audit) are bundled as certified JSON and re-audited by the verifiers; their generators live in `proofs/full_runs/`.

To rebuild both PDFs from source (`pdflatex`):

```bash
(cd manuscript && pdflatex main.tex && pdflatex main.tex && pdflatex main.tex)
(cd companion && pdflatex paper5_ext_proofs.tex && pdflatex paper5_ext_proofs.tex)
```

---

### Headline Certified Outcomes (Revision v2.1 + `PR-P5-EXT`)

1. **Canonical Polar Connection (`E4`/`E3`):** the per-bond map `R_b = polar(E(v) P_{π_b} E(u)^{-1})` is the unique Frobenius-optimal orthogonal map in `O(3)`, with every certified face holonomy in `SO(3)`. The Levi-Civita question is **split-confirmed** on the two canonical 3D cells: `TRI_7` carries `LC-REJECT`, and `corner_wedge_5v` carries an irreducible discrete loop closure defect (continuum Cartan torsion fenced at `E0`).
2. **Adjudication Correction #13 (`P5-E4`):** a trace-normalization factor `2J + 1 = 3` on `TRI_7`'s `J = 1` ground multiplet in the legacy `r16` executor is diagnosed to `5.00e-16`. The true trace-1 static ground state has `S_op = 0.20896` against `S_met = 0.37588`, a deficit of `44.41%` (the legacy value was `3.71%`). The sealed `LC-REJECT` verdict is unchanged. **Correction #14:** the left-acting vertex reflection `E(v) -> diag(g_v,1,1) E(v)` removes all negative determinants on both `H_1 = 0` disks (the non-contractible-loop `Z_2` census is vacuous-by-cycle-rank). `P5-E5b` generalizes this with a 6-vertex triangular-prism `H^1(K; Z_2) ≅ H_1(K; Z_2) = Z_2` obstruction witness (`E4`).
3. **Both technical open rows of the `r11`–`r16b` ledger are closed:** the `C_8` cone hardware gate (`P5-E2`, `dim ≈ 28,500`, eigen-residuals `≤ 1.1e-13`, plus `C_4`–`C_12` Haldane band closure with `v_s → 2.4758`) and the `N = 8` full 3-axis kernel arm (`P5-E3`, `dim = 227,475`, `res ≤ 3.9e-12`, `O(g)` direct kernels, `+O(g^2)` second-order `K*_AC`, `O(g^2)` Zeno burdens).
4. **Paper II Theorem A Item 3 (`P5-E1`, `E4`):** exact boundary completeness / incompleteness dichotomy for the internal single-site covariance metric `g_cov` (finite-length incompleteness at `L_r2 = 0.577218` and at the elliptically polarized pure state with `det C = 1/16`).
5. **No-Go XV, Defect D7, and `Φ_b^LJ` (`P5-E4`):** `E4` proof that every continuous-time linear GKSL equation leaves the Hamiltonian scale `r` free. The zero-parameter Lie–Jordan Kraus channel `Φ_b^LJ` at the canonical phase `φ = π/2` breaks No-Go XIV **explicitly** (never spontaneously) with `H_eff = -(1/3) P_b^(0) + (1/9) P_b^(1)`. On `chain_N4` the non-adjacent triples carry `|χ| = 0.068881`.
6. **Dynamic `z_max ≤ 3` growth selection (`P5-E5a`):** `12/12` dynamical-regime wins (`14/15` including the static regime, honestly reported as non-uniform).
7. **Clean-room self-containment (`P5-E6`):** the previously `UNPUSHED-ARCHIVED` dependencies of Paper V are retired from first principles. An honesty probe (`N = 2 → 3` Open Expansion, 9 active modes across 8 distinct decay rates) certifies why `κ_past` and `λ_∞` remain genuine large-`N` / Part II targets.

All 99 quantitative macros regenerate deterministically from the bundled JSONs. No finite-dimensional algebraic row remains open; the three `E0`-fenced continuum / thermodynamic rows are handed to Part II (*Continuum Reconciliation*, Paper VI).

---

### Archival Provenance & Licensing

Synced from the private Part I archival repositories `philip7378/Rcf-Theory` (immutable Part I seal tag `part1-v2.0-seal @ 1a0c7d3`), `philip7378/artifacts- @ d482627`, and the frozen exploratory corpus `philip7378/Rcf-document @ 505d269`. All data and scripts required for independent verification of Paper V are bundled directly in this public repository.

**Dual License:**
- **CC-BY-4.0** (`LICENSE-CC-BY-4.0`): Manuscripts, PDFs, LaTeX sources, documentation, pre-registrations, and certified JSON datasets.
- **MIT** (`LICENSE-MIT`): Python verification and simulation scripts.
