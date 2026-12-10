# Educational Companion Suite (G14) for Joyce $G_2$ at $a = 1/300$

This folder contains the complete 7-artifact multimodal educational companion suite built as a plain-language, passage-by-passage cross-validation of every substantive line (`1..635`) of [`manuscript/paper_a300.tex`](../manuscript/paper_a300.tex).

> **Honest Gate Status (`EXIT 2 PARTIAL`, `0 ERROR`s):** All automated checks in [`g14_receipt_2026-12-09.json`](g14_receipt_2026-12-09.json) pass with zero errors (`60/60` passages covering `100%` of nonblank manuscript lines, `0` unaccounted lines, `16/16` claim inventory coverage, `13/13` load-bearing claims, `14/14` glossary terms literally defined on first use, Flesch-Kincaid grade `6.23 <= 10`, max sentence `23 <= 25` words, `0` LaTeX overfull boxes across `211` total PDF pages). Five human sign-off rows remain explicitly `PENDING` (independent human claim review, plain-language audience review, scored 12-item transfer assessment, human transfer verdict, and final G12 human sign-off) and are displayed transparently on every deliverable.

## Deliverables (7 Artifacts)

| Artifact | Format | Scope & Size | Best Used For |
|---|---|---|---|
| **[G2_A300_Companion.pdf](G2_A300_Companion.pdf)** | PDF (`81` pp, `705 KB`) | All `60` passages (`P01`-`P60`) with authentic LaTeX math symbols and plain-English explanations | Complete linear reading alongside the manuscript |
| **[G2_A300_Companion_Interleaved.pdf](G2_A300_Companion_Interleaved.pdf)** | PDF (`98` pp, `965 KB`) | Compiled manuscript LaTeX excerpt box directly above each plain-English walkthrough | Side-by-side line-by-line checking of every equation and bound |
| **[G2_A300_Study_Guide.pdf](G2_A300_Study_Guide.pdf)** | PDF (`16` pp, `411 KB`) | 12 structured lessons, 14-term glossary, 6 mechanisms, 12-item transfer assessment + rubric, full 60-passage index | Fast orientation, self-study, and teaching |
| **[G2_A300_Slides.pdf](G2_A300_Slides.pdf)** | PDF (`16` frames, `350 KB`) | Visual executive and seminar slide deck with real LaTeX math symbols | Talks, seminar walkthroughs, and 10-minute overview |
| **[G2_A300_Interactive_Lab.html](G2_A300_Interactive_Lab.html)** | Offline HTML5 (`352 KB`) | Interactive Banach contraction sandbox (`kappa`, `r`, `L`, margin), 12-item graded quiz, searchable 60-passage explorer | Download and open directly in any browser (zero external scripts) |
| **[G2_A300_Companion.md](G2_A300_Companion.md)** | Markdown (`269 KB`, `43,582` words) | Canonical text source of all `60` passages | Reading in-browser on GitHub, grepping, or diffing |
| **[G2_A300_Study_Guide.md](G2_A300_Study_Guide.md)** | Markdown (`51 KB`, `7,878` words) | Complete Markdown version of the study guide and assessment | Reading in-browser on GitHub |

## Provenance & Cross-Validation Receipts

- [G14_CROSS_VALIDATION_SUMMARY_2026-12-09.md](G14_CROSS_VALIDATION_SUMMARY_2026-12-09.md): Build QA summary, locked SHA-256 hashes, and open human sign-off checklist.
- [g14_receipt_2026-12-09.json](g14_receipt_2026-12-09.json): Machine-generated G14 gate receipt locked to `manuscript/paper_a300.tex` (`sha256: 5ca342cf10e2aed1c79a0d634633aceccabd31596be25fab0e56c1705c652a28`).
- [G14_MANIFEST.json](G14_MANIFEST.json): Complete schema-v2 manifest mapping every passage `P01`-`P60` to exact line spans, SHA-256 excerpt hashes, evidence classes, and QA logs.
