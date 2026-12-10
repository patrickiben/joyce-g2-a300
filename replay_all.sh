#!/usr/bin/env bash
# Unified One-Command Self-Contained Clean-Room Verification for Joyce G_2 Existence at a = 1/300.
#
# Modes:
#   bash replay_all.sh               # Verifies SHA256SUMS.txt, stages an isolated clean-room copy,
#                                    # deletes regenerable data/step01..06_08 and step06_14 outputs
#                                    # (keeping pinned data/step07_09_* in smoke mode), executes
#                                    # Phases 1-4 (including live Step 7 Pole 6 Kind 0 smoke check
#                                    # matching pinned MPFR energy exactly and row within cross-platform
#                                    # FP-proposal tolerance <= 1e-6, plus full Steps 10-14),
#                                    # verifies bit-exact .dat reproducibility (5/5 regenerated in
#                                    # smoke mode; 6/6 in --full-step07 mode) and cross-track parity,
#                                    # compiles and kernel-checks Lean 4 (zero sorry, zero custom axioms,
#                                    # zero native_decide, zero Mathlib), and re-verifies that this
#                                    # repository directory remains 100% unmodified (~6.7 min).
#   bash replay_all.sh --full-step07 # Also deletes data/step07_09_* in the sandbox and regenerates
#                                    # all 21 Step 7 pole-kind jobs + Steps 8-9 from scratch (~69 min).
set -euo pipefail

export PATH="$HOME/.elan/bin:/Library/TeX/texbin:/opt/homebrew/bin:$PATH"

ROOT="$(cd "$(dirname "$0")" && pwd)"
WORK_BASE="$(mktemp -d "${TMPDIR:-/tmp}/g2-a300-cleanroom-verify.XXXXXX")"
trap 'rm -rf "$WORK_BASE"' EXIT

FULL_STEP07=0
THREADS=12
while [[ $# -gt 0 ]]; do
  case "$1" in
    --full-step07)
      FULL_STEP07=1
      shift
      ;;
    --threads)
      THREADS="$2"
      shift 2
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 2
      ;;
  esac
done

echo "=== Clean-Room Joyce G_2 Existence Proof at a = 1/300: Unified 4-Track Verification ==="
echo "Root: $ROOT (full_step07=$FULL_STEP07, threads=$THREADS)"

# 0. Verify cryptographic SHA-256 manifest of all tracked repository files before replay
verify_manifest() {
  PYTHONDONTWRITEBYTECODE=1 python3 -B - "$ROOT" << 'PY'
import hashlib, pathlib, sys

root = pathlib.Path(sys.argv[1])
manifest = root / "SHA256SUMS.txt"
if not manifest.is_file():
    raise RuntimeError("Missing SHA256SUMS.txt")

lines = [ln.strip() for ln in manifest.read_text(encoding="utf-8").splitlines() if ln.strip()]
seen = set()
for ln in lines:
    expected, rel = ln.split(None, 1)
    rel = rel.lstrip("*").strip()
    if rel in seen:
        raise RuntimeError(f"Duplicate entry in SHA256SUMS.txt: {rel}")
    seen.add(rel)
    p = root / rel
    if not p.is_file():
        raise RuntimeError(f"Missing tracked file: {rel}")
    actual = hashlib.sha256(p.read_bytes()).hexdigest()
    if actual != expected:
        raise RuntimeError(f"SHA-256 mismatch for {rel}: {actual} != {expected}")

actual_files = {
    str(p.relative_to(root))
    for p in root.rglob("*")
    if p.is_file()
    and p.name not in {"SHA256SUMS.txt", ".DS_Store"}
    and ".git" not in p.parts
    and ".lake" not in p.parts
    and "build" not in p.parts
    and "__pycache__" not in p.parts
    and not (p.parent.name == "verification" and p.suffix == ".log")
}
if seen != actual_files:
    missing = sorted(actual_files - seen)
    extra = sorted(seen - actual_files)
    raise RuntimeError(f"SHA256SUMS.txt file list mismatch: missing={missing}, extra={extra}")

print(f"SHA256_MANIFEST_A300=PASS ({len(seen)}/{len(seen)} tracked repository files verified)")
PY
}

verify_manifest

# 1. Stage isolated clean-room workspace and delete regenerable outputs so every stage runs fresh
WORK="$WORK_BASE/repo"
mkdir -p "$WORK"
tar -C "$ROOT" \
  --exclude="./.git" \
  --exclude="./build" \
  --exclude="./education" \
  --exclude="./lean4/.lake" \
  --exclude="./verification/*.log" \
  --exclude="*/__pycache__" \
  --exclude=".DS_Store" \
  -cf - . | tar -C "$WORK" -xf -

rm -f \
  "$WORK/data/step01_03_summary_a300.json" \
  "$WORK/data/step02_jets_a300.dat" \
  "$WORK/data/step02_summary_a300.json" \
  "$WORK/data/step04_trial_a300.dat" \
  "$WORK/data/step04_summary_a300.json" \
  "$WORK/data/step05_plain_a300.dat" \
  "$WORK/data/step05_summary_a300.json" \
  "$WORK/data/step06_exact_a300.json" \
  "$WORK/data/step06_08_exact_a300.dat" \
  "$WORK/data/step08_parametrix_exact_a300.json" \
  "$WORK/data/step10_exact_a300.json" \
  "$WORK/data/step06_14_kappa_a300.dat" \
  "$WORK/data/step06_14_summary_a300.json"

if [[ "$FULL_STEP07" -eq 1 ]]; then
  rm -f "$WORK/data/step07_09_model_a300.dat" "$WORK/data/step07_09_summary_a300.json"
  bash "$WORK/replay_phase4.sh" --full-step07 --threads "$THREADS"
else
  bash "$WORK/replay_phase4.sh" --threads "$THREADS"
fi

# 2. Verify bit-exact reproducibility of all regenerated .dat contracts & cross-track parity
PYTHONDONTWRITEBYTECODE=1 python3 -B "$WORK/verification/audit_cross_track_parity_a300.py" "$WORK"
PYTHONDONTWRITEBYTECODE=1 python3 -B -OO "$WORK/verification/audit_cross_track_parity_a300.py" "$WORK"

PYTHONDONTWRITEBYTECODE=1 python3 -B - "$ROOT" "$WORK" "$FULL_STEP07" << 'PY'
import pathlib, sys

root, work = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
full_step07 = int(sys.argv[3])
dat_files = [
    "data/step02_jets_a300.dat",
    "data/step04_trial_a300.dat",
    "data/step05_plain_a300.dat",
    "data/step06_08_exact_a300.dat",
    "data/step06_14_kappa_a300.dat",
]
if full_step07:
    dat_files.insert(4, "data/step07_09_model_a300.dat")
for rel in dat_files:
    b_ref = (root / rel).read_bytes()
    b_new = (work / rel).read_bytes()
    if b_ref != b_new:
        raise RuntimeError(f"Regenerated contract {rel} differs from pinned repository copy!")
mode_lbl = "full cold mode" if full_step07 else "smoke mode (step07_09 pinned + Pole 6 Kind 0 live checked)"
print(f"DETERMINISTIC_DAT_REPRODUCIBILITY=PASS ({len(dat_files)}/{len(dat_files)} regenerated .dat contracts byte-identical; {mode_lbl})")
PY

# 3. Track 4: Compile and kernel-check Lean 4 formalization (zero sorry, zero custom axioms, zero Mathlib)
echo ""
echo "=== [Track 4] Lean 4 Kernel-Checked Formalization (a = 1/300, s = 1/12000, r = 1/1250) ==="
(
  cd "$WORK/lean4"
  lake build
  AXIOM_OUT="$(lake env lean G2Proof.lean 2>&1)"
  printf '%s\n' "$AXIOM_OUT"
  if printf '%s\n' "$AXIOM_OUT" | grep -qE "sorryAx|Lean\.ofReduceBool"; then
    echo "ERROR: Forbidden axiom detected in Lean 4 output!" >&2
    exit 1
  fi
)

PYTHONDONTWRITEBYTECODE=1 python3 -B - "$WORK/lean4" << 'PY'
import pathlib, re, sys

lean_root = pathlib.Path(sys.argv[1])
lean_files = sorted(lean_root.rglob("*.lean"))
if len(lean_files) < 7:
    raise RuntimeError(f"Expected >= 7 Lean files, found {len(lean_files)}")
for p in lean_files:
    raw = p.read_text(encoding="utf-8")
    n_lines = len(raw.splitlines())
    if n_lines >= 800:
        raise RuntimeError(f"Lean file {p.name} exceeds < 800 lines: {n_lines}")
    stripped = re.sub(r"/-.*?-/", "", raw, flags=re.S)
    stripped = re.sub(r"--[^\n]*", "", stripped)
    for kw in ("sorry", "admit", "axiom", "native_decide"):
        if re.search(rf"\b{kw}\b", stripped):
            raise RuntimeError(f"Forbidden Lean keyword {kw!r} found in {p}")
print(f"LEAN4_STATIC_AND_AXIOM_AUDIT=PASS ({len(lean_files)} Lean files, 0 sorry, 0 admit, 0 custom axiom, 0 native_decide)")
PY

# 4. Re-verify SHA-256 manifest to confirm the repository directory was left 100% unmodified
verify_manifest

echo ""
echo "ALL_A300_CLEANROOM_FOUR_TRACKS_PASSED=TRUE"
