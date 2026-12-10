# G14 Educational-Companion Cross-Validation Summary (2026-12-09)

## 1. Cross-Validation Purpose and Outcome

This full 60-passage G14 Educational Companion Suite was built **strictly after the G12 linear read-through freeze** and **strictly before public Zenodo archiving**, then re-locked after embedding the minted Zenodo DOI (`10.5281/zenodo.25029990`, Version 1.0.0 `10.5281/zenodo.25029991`) into `manuscript/paper_a300.tex`. It serves as a complete passage-by-passage plain-language cross-validation of every substantive line (`1..635`) of `manuscript/paper_a300.tex`.

- **Locked Manuscript SHA-256 (with Zenodo DOI):** `5ca342cf10e2aed1c79a0d634633aceccabd31596be25fab0e56c1705c652a28` (`635` lines, `17` A4 pages)
- **Locked Companion SHA-256:** `b5b8b11e838223f5a91f430a026af368a878c1290c4612d8c6748eabf07e07b6` (`60` passages `P01`-`P60`, `269 KB`, `11,058` ordinary-language words)
- **Cross-Validation Verdict (`[CERTIFIED / PROVED]` on all machine-checkable domains):**
  - **0 manuscript defects or logical gaps exposed** across all 60 passages covering 100% of nonblank lines (`unaccounted_nonblank_lines: 0`, `declared_overlaps: 5`, `structural_exclusions: 2`, `16/16` G9 claims + `13/13` load-bearing claims covered, `14/14` jargon terms literally defined at first use in strict order, `0` unrecorded numeric tokens, overall ordinary-language Flesch-Kincaid grade `6.23 <= 10`, max sentence `23 <= 25` words, `0` em dashes, `0` cryptic `E`-codes or `(P03-P04)` tags anywhere on slides or study guide).
  - **Visual & interactive QA catches fixed during build:**
    1. Added `math_typeset.py` converting all ASCII math notation into authentic LaTeX math symbols ($G_2$, $\widetilde{\phi}$, $\phi_a$, $\eta$, $\delta\eta$, $C^\infty$, $C^{0,1/2}$, $\sqrt{2}$, $\sqrt{3}$, $\pi_1(T^7/\Gamma)$, $\mathbb{R}^4/\{\pm 1\}$, $T^7/(\mathbb{Z}/2)^3$, $\kappa_P$, $\kappa_H$, $\widetilde{u}$, $\|\tau\|_{\infty,g}$, $10^{-5}$, $a^4/4$) across all 4 PDFs (211 total pages) and Unicode/HTML math symbols across `G2_A300_Interactive_Lab.html`, while protecting filenames, Lean module paths, ALL_CAPS constants, and CLI flags (`--full-step07`) in monospace `\texttt{...}` / `<code>...</code>`.
    2. Upgraded `G2_A300_Companion_Interleaved.pdf` to preserve real compiled LaTeX math (with balanced nested `align*`/`split` depth tracking and all 20 manuscript math macros) inside every shaded manuscript excerpt box.
    3. Compacted the cover TOC so all 9 sections fit on Page 1 with zero orphan Page 2 and zero literal `~` in section titles.
    4. Added `\allowbreak{}` inside 12+ digit rational numerators/denominators so all 4 PDFs compile with **0 LaTeX errors and 0 overfull boxes**.
    5. Kept all 4 mathematical global nonclaims strictly focused on the theorem and verification boundaries on Slide 4 and in every artifact, added a clean reader-facing editorial status note, and verified baseline `331.8928 -> slope 0.917492 / margin 0.00004075`, sensitivity fail/reset, all 12 quiz cards (`attempts=24, overall=12/12, core=4, boundary=4, transfer=4`), and 60-passage filter in Node.js DOM + headless Chrome.

## 2. Automated Gate Verification

- **`g14_companion_gate.py --selftest`:** **PASS (`EXIT 0`: baseline + 9 required mutations caught)**.
- **`g14_companion_gate.py` live check (`g14_receipt_2026-12-09.json`):** **`PARTIAL (EXIT 2)` with `0 ERROR`s** across every schema-v2 domain (`MULTIMODAL`: `DOCUMENT`, `DECK`, `INTERACTIVE`; `7` shipped artifacts; `25` distinct QA evidence files).
- **The ONLY 5 open rows are the honestly open human sign-offs (never forged by any agent):**
  1. `G12_NOT_GREEN`: Author Patrick Iben's final human sign-off on the G12 linear read-through.
  2. `CLAIM_REVIEW_PENDING`: Human claim review of `G2_A300_Companion.md` against `paper_a300.tex`.
  3. `PLAIN_LANGUAGE_REVIEW_PENDING`: Human audience review of plain-language clarity and jargon definitions.
  4. `ASSESSMENT_RESULTS_PENDING`: Human completion/scoring of the locked 12-item transfer assessment + 4-criterion one-sentence teach-back rubric (`>= 10/12` overall, `4/4` boundary, `>= 3/4` transfer, `4/4` teach-back).
  5. `HUMAN_VERDICT_PENDING`: Named human `GREEN` transfer verdict sign-off.

## 3. Multimodal Shipped Deliverables (All 7 Artifacts)

| Deliverable | Kind | Size / Pages | Machine QA Status |
|---|---|---|---|
| [G2_A300_Companion.pdf](G2_A300_Companion.pdf) | `PDF` (`DOCUMENT`) | `81` pp, `705 KB`, `0` overfulls | `text_qa`, `render_qa` (PNGs inspected), `accessibility_qa`, `semantic_equivalence`: all `GREEN` |
| [G2_A300_Companion_Interleaved.pdf](G2_A300_Companion_Interleaved.pdf) | `PDF` | `98` pp, `965 KB`, `0` overfulls | `text_qa`, `render_qa` (real LaTeX math boxes inspected), `accessibility_qa`: all `GREEN` |
| [G2_A300_Study_Guide.pdf](G2_A300_Study_Guide.pdf) | `PDF` | `16` pp, `411 KB`, `0` overfulls | `text_qa`, `render_qa` (glossary, 12 lessons, rubric, 60-passage index inspected), `accessibility_qa`: all `GREEN` |
| [G2_A300_Slides.pdf](G2_A300_Slides.pdf) | `PDF` (`DECK`) | `16` frames, `350 KB`, `0` overfulls | `text_qa`, `render_qa` (all 16 frames inspected, zero `E`/`P` codes), `accessibility_qa`, `semantic_equivalence`: all `GREEN` |
| [G2_A300_Interactive_Lab.html](G2_A300_Interactive_Lab.html) | `HTML` (`INTERACTIVE`) | `352 KB` offline | `text_qa`, `render_qa` (Chrome PNG inspected), `accessibility_qa`, `practice_feedback` (Node DOM verified), `semantic_equivalence`: all `GREEN` |
| [G2_A300_Companion.md](G2_A300_Companion.md) | `MARKDOWN` | `269 KB` (`43,582` words) | `text_qa: GREEN` (canonical G14 source, `60` passages `P01`-`P60`) |
| [G2_A300_Study_Guide.md](G2_A300_Study_Guide.md) | `MARKDOWN` | `51 KB` (`7,878` words) | `text_qa: GREEN` (all 4 mathematical nonclaims + all 60 passage titles verbatim) |
