# G₂ geometry on a Joyce manifold

**How small is “sufficiently small”?** Joyce’s construction gives a metric with full G₂ holonomy when the scale of the repair is small enough. This paper gives a concrete answer on one closed seven-dimensional manifold, **a = 1/300**.

The proof starts with an approximate geometry and bounds the correction needed to make it torsion-free. The verification kit brings together rigorous numerical bounds, exact arithmetic and Lean 4 proofs of selected steps. The [paper](manuscript/paper_a300.pdf) explains how the estimates apply to the geometry.

**[YouTube tutorial · 5:16](https://youtu.be/dUPDVfj7xZI)** · **[Interactive module](https://patrickiben.github.io/patrickiben/g2/)** · **[Educational companion (PDF)](education/G2_A300_Companion.pdf)** · [Chapters and transcript](https://patrickiben.github.io/patrickiben/g2/tutorial/transcript.html)

<a href="https://youtu.be/dUPDVfj7xZI"><img src="https://raw.githubusercontent.com/patrickiben/patrickiben/main/docs/g2/tutorial/cover.png" width="448" alt="Watch G₂ Geometry: How Small Is Small Enough?"></a>

**Try it yourself.** In the [seven-point diagram](https://patrickiben.github.io/patrickiben/g2/), select −356 to see the circle. In the [contraction lab](https://patrickiben.github.io/patrickiben/g2/tutorial/lab.html#sec-sandbox), raise the starting defect to 1.15×. The margin turns negative while the slope stays below one. Which part of the argument loses its guarantee?

[Read the paper](manuscript/paper_a300.pdf) · [Run the verification](#one-command-end-to-end-verification) · [Study guide, slides and companion materials](education/README.md)

**Related work.** The [G₂ interval project](https://github.com/patrickiben/joyce-g2-interval) follows the period as the scale varies from 1/300 to 1/100. [Watch the interval tutorial](https://youtu.be/aqZXUMOGEQg) or [explore the interactive lab](https://patrickiben.github.io/joyce-g2-interval/education/Marked_G2_Interactive_Lab.html).

## Fixed-scale existence proof at $a = 1/300$

[![Zenodo Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25029990.svg)](https://doi.org/10.5281/zenodo.25029990)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

This repository is a clean-room, 100% self-contained computer-assisted existence proof architecture for a smooth torsion-free metric of full holonomy $G_2$ on Joyce's closed Eguchi-Hanson resolution $M$ of $T^7/(\mathbb{Z}/2)^3$ at fixed bolt scale $a = 1/300$ (ambient period $1$, chord scale $s = 1/12000$, dipole amplitude $B_a = a^4/4 = 1/32{,}400{,}000{,}000$, Banach ball radius $r = 1/1250$).

- **Manuscript:** [`manuscript/paper_a300.pdf`](manuscript/paper_a300.pdf) (`17` pages A4, LaTeX source in [`manuscript/paper_a300.tex`](manuscript/paper_a300.tex)); submitted to *SIGMA* (Diamond Open Access) on December 9, 2026.
- **Permanent Software Archive (Zenodo):** [https://doi.org/10.5281/zenodo.25029990](https://doi.org/10.5281/zenodo.25029990) (concept DOI; Version 1.0.0: [https://doi.org/10.5281/zenodo.25029991](https://doi.org/10.5281/zenodo.25029991)).
- **Educational Companion Suite (`education/`):** Complete 60-passage plain-language companion, interleaved math edition, 16-page study guide, 16-frame seminar deck, and offline HTML5 interactive lab (see [`education/README.md`](education/README.md)).

## Headline Certified Result (Theorem 1.1 & Corollary 1.2)

At $a = 1/300$, $s = 1/12000$, and $r = 1/1250$, the smooth closed approximate $G_2$ three-form $\phi_a$ on $M$ admits a smooth exact perturbation $\widetilde{\phi} = \phi_a + d\eta \in [\phi_a]$ satisfying $d\widetilde{\phi} = 0$, $d^*\widetilde{\phi} = 0$, $N_{1/12000}(\widetilde{\phi} - \phi_a) \le 1/1250$, and full holonomy $\mathrm{Hol}(g_{\widetilde{\phi}}) = G_2$, certified with:

- **Zero-trial global defect ($\widetilde{u} \equiv 0$):** $D_0 \le 2.998755 \times 10^{-5}$
- **Plain-inverse constant:** $K = K_\infty + K_{1/2} \le 13.080533$, giving $L = K D_0 \le 0.000392254 < 0.0005$
- **Differentiated-inverse constant:** $\kappa \le 331.892801$
- **Strict Banach contraction on $B_r(0)$:** $\kappa (a_0 + b_0 r) r \le 0.917492 < 1$ (positive contraction margin $\ge 4.075 \times 10^{-5}$)

## Core Engineering & Proof Principles

1. **Zero legacy archived-receipt gaps:** Every numerical certificate (including Step 2's 602-cell physical jet cover, Step 4's smooth zero-trial defect and transported norm, Step 5's plain inverse, and Steps 6-14's differentiated inverse) is produced directly from audited source code in this repository, with zero binary64 shortcuts and zero external black-box CAS libraries.
2. **Strict arithmetic tiers:**
   - **Exact $\mathbb{Q}$ (`step01_03_exact/`, `step04_trial/`, `step05_plain/`, `step06_09_core_model/`, `step10_14_kappa/`):** Pure Python 3 standard library `fractions.Fraction` (zero float literals, zero `float()` calls, zero bare `assert` statements, zero external CAS imports; verified by AST audit in normal and `-OO` modes).
   - **Outward-rounded MPFR-192/256/640 (`common/`, `step02_jets/`, `step01_03_mpfr/`, `step04_trial/`, `step05_plain/`, `step06_09_core_model/`, `step10_14_kappa/`):** Pure C11 + GMP/MPFR compiled with `-std=c11 -O3 -Wall -Wextra -Werror` and never `-ffast-math`, with exact `mpfr_cmp_q` rational acceptance predicates. Verified warning-free and byte-identical on `.dat` outputs under both `clang` (macOS arm64) and `gcc` (Linux x86-64).
   - **Formal assembly (`lean4/`):** Lean 4 (`v4.35.0`, zero `sorry`, zero custom axioms, zero `native_decide`, zero Mathlib), depending strictly on standard `{propext, Classical.choice, Quot.sound}`.
3. **Provenance alignment with Zenodo v1.0.0:** Every proof, source code, data contract, Lean 4, and manuscript file (`110` files) in this repository is byte-identical to Zenodo Version 1.0.0 (`10.5281/zenodo.25029991`). This GitHub edition adds `.git` exclusion in `replay_all.sh` so `git clone && bash replay_all.sh` runs cleanly, updates `README.md` with the live Zenodo DOI and educational links, adds `.gitignore`, and bundles the `education/` G14 suite (all tracked in `SHA256SUMS.txt`).

## One-Command End-to-End Verification

```bash
bash replay_all.sh                # 4-track isolated verification: regenerates Steps 1-6 & 10-14 + live Pole 6 Kind 0 smoke check against pinned step07_09 + Lean 4 (~7 min, portable across macOS/Linux & clang/gcc, leaves repo unmodified)
bash replay_all.sh --full-step07  # Complete cold regeneration from scratch including all 21 Step 7 pole-kind jobs + Steps 8-9 (~69 min)
shasum -a 256 -c SHA256SUMS.txt   # Cryptographic integrity check of all tracked repository files
```

Individual phase runners (`replay_phase1.sh` through `replay_phase4.sh`) are also available for targeted phase re-execution.

## Educational Companion Suite (`education/`)

For readers, referees, students, and non-specialists who want a line-by-line plain-English walkthrough of the proof alongside the formal manuscript, [`education/`](education/README.md) ships 7 multimodal deliverables covering 100% of `manuscript/paper_a300.tex` (`60` passages, Flesch-Kincaid grade `6.23`, `0` automated verification errors; independent human reader review and transfer-assessment scoring have not yet been recorded):

- **[Full 60-Passage Companion (PDF, 81 pp)](education/G2_A300_Companion.pdf)** | **[Markdown](education/G2_A300_Companion.md)**
- **[Interleaved Companion with Compiled Manuscript Equations (PDF, 98 pp)](education/G2_A300_Companion_Interleaved.pdf)**
- **[Study Guide, Glossary & 12-Item Transfer Assessment (PDF, 16 pp)](education/G2_A300_Study_Guide.pdf)** | **[Markdown](education/G2_A300_Study_Guide.md)**
- **[Seminar Slide Deck (PDF, 16 frames)](education/G2_A300_Slides.pdf)**
- **[Offline HTML5 Interactive Banach Lab & Quiz](education/G2_A300_Interactive_Lab.html)** (download and open locally in any browser)

## Directory Layout

- `common/`: Outward-rounded MPFR-192 interval arithmetic (`mpfr_iv.h`), ball arithmetic (`mpfr_ball.h`), order-3 and order-4 interval Taylor-jet arithmetic (`mpfr_jet3.h`, `mpfr_jet4.h`), and unit tests (`test_mpfr_jet3.c`).
- `contracts/`: Frozen inter-stage prose-to-code data and norm contracts (`step02_contract.md`, `step04_contract.md`, `step05_contract.md`, `step06_14_contract.md`).
- `data/`: Exact rational collar coefficients (`phi_a300_collar_coeffs.{json,dat}`) and freshly certified Step 2/3/4/5/6-14 outputs (`archived_receipts_used = 0`, `R9 = 0`, zero `.npz` blobs).
- `step01_03_exact/`: Pure exact-$\mathbb{Q}$ verification of Step 1 Taylor Gram matrices, Step 2 charts/quaternions/metric-map/bolt lifts, Step 3 weak form/Cartan curvature/$63 + 71$ Sturm minors/Hardy identities/volume, topology, and Stokes gauge identities.
- `step02_jets/`: Clean-room C11/MPFR-192 Step 2 periodic Ewald + sharp continuum torsion + 602-cell physical jet cover certifier.
- `step01_03_mpfr/`: Clean-room C11/MPFR-192 Step 1 Taylor + Step 3 coercivity and Corollary 3.3 energy certifier consuming fresh Step 2 outputs.
- `step04_trial/`: Clean-room exact-$\mathbb{Q}$ radial/linearized-PDE/cutoff torsion proofs (`test_step04_identities_exact.py`) and C11/MPFR-192 zero-trial ($\widetilde{u} \equiv 0$) global defect certifier (`cert_step04_trial_a300.c`).
- `step05_plain/`: Clean-room exact-$\mathbb{Q}$ Hodge/Weitzenbock/Bernstein proofs (`test_step05_exact.py`) and modular C11/MPFR-192 zero-receipt plain-inverse certifier (`cert_step05_plain_a300.c` + 7 headers, all `< 800` lines) certifying $K = K_\infty + K_{1/2} \le 13.080533$.
- `step06_09_core_model/`: Clean-room exact-$\mathbb{Q}$ $G_2$ Calderon-Zygmund contact/driven-ball and $\mathrm{EH}_1$ Cartan parametrix proofs (`test_step06_exact_a300.py`, `test_step08_parametrix_exact_a300.py`) plus 21-module C11/MPFR-192 core model certifier (`cert_step07_09_model_a300.c` + 20 headers, all `< 800` lines) on $\mathrm{EH}_1 \times T^3_{150}$ (`R_MAX = 180`, zero `.npz` blobs) certifying $X_{\mathrm{model,core}} \le 145.1407$ and $\mathrm{PAIR}_{\mathrm{model,core}} \le 38.4359$.
- `step10_14_kappa/`: Clean-room exact-$\mathbb{Q}$ Theorem F flattening/Peter-Weyl/Bochner proofs (`test_step10_exact_a300.py`) plus 19-module C11/MPFR-192 undifferentiated field, core model-to-manifold discrepancy, zero-receipt (`R9 = 0`) noncore 7D enclosure, four-zone $\kappa$, and Banach fixed-point certifier (`cert_step10_14_kappa_a300.c` + 18 headers, all `< 800` lines) certifying $\kappa \le 331.8929$ and strict Banach contraction at $r = 1/1250$ (`slope <= 0.917492 < 1`).
- `lean4/`: Machine-checked Lean 4 (`leanprover/lean4:v4.35.0`, zero `sorry`, zero custom axioms, zero `native_decide`, zero Mathlib) formalization of all 53 exact rational witness constants (`ExactWitness.lean`), Joyce (1996) affine conjugacy and abstract van Kampen pushout (`JoyceTopology.lean`), Banach contraction on a closed ball (`RealField.lean`, `BanachContraction.lean`), Stokes gauge removal, and conditional assembly of Theorem 1.1 and Corollary 1.2 (`Theorem1AndCorollary2.lean`).
- `manuscript/`: Complete self-contained 17-page manuscript (`paper_a300.tex`, `references.bib`, `paper_a300.bbl`, `paper_a300.pdf`) presenting the zero-receipt existence proof at $a = 1/300, s = 1/12000, r = 1/1250$.
- `verification/`: Cross-track exact-rational parity auditor (`audit_cross_track_parity_a300.py`) and sanitized unified 4-track verification log (`phase5_replay_all.log`).
- `education/`: Full 7-artifact G14 educational companion suite, cross-validation summary, manifest, and gate receipt.
