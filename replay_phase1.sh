#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

echo "=== Clean-Room a = 1/300 Phase 1 Verification Replay ==="
echo "Root: $ROOT"

# 1. AST purity check on all certified Python scripts (0 bare assert, 0 float literals, 0 float() calls)
PYTHONDONTWRITEBYTECODE=1 python3 -B - "$ROOT" << 'PY'
import ast, pathlib, sys
root = pathlib.Path(sys.argv[1])
scripts = sorted((root / "step01_03_exact").glob("*.py"))
if not scripts:
    raise RuntimeError("No Python scripts found in step01_03_exact/")
for p in scripts:
    tree = ast.parse(p.read_text(), filename=str(p))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise RuntimeError(f"Forbidden bare assert in {p.name}:{node.lineno}")
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise RuntimeError(f"Forbidden float literal in {p.name}:{node.lineno}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            raise RuntimeError(f"Forbidden float() call in {p.name}:{node.lineno}")
print(f"AST_PURITY=PASS ({len(scripts)} Python scripts: 0 bare assert, 0 float literal, 0 float() call)")
PY

# 2. Track 1: Pure Exact-Q Python Proofs
PYTHONDONTWRITEBYTECODE=1 python3 -B "$ROOT/step01_03_exact/test_topology_and_bolt_exact.py"
PYTHONDONTWRITEBYTECODE=1 python3 -B "$ROOT/step01_03_exact/test_steps_1_2_3_exact_a300.py"

# 3. Compile & run audited MPFR-192 interval + jet3 unit tests
CC="${CC:-clang}"
INC_BREW="-I/opt/homebrew/include"
LIB_BREW="-L/opt/homebrew/lib"
CFLAGS="-std=c11 -D_POSIX_C_SOURCE=200809L -O3 -Wall -Wextra -Werror"

"$CC" $CFLAGS $INC_BREW -I"$ROOT/common" \
  "$ROOT/common/test_mpfr_jet3.c" -o "$TMPDIR_WORK/test_mpfr_jet3" $LIB_BREW -lmpfr -lgmp
"$TMPDIR_WORK/test_mpfr_jet3"

# 4. Compile & run Clean-Room Step 2 MPFR-192 602-cell Jet Cover Certifier (writes fresh data/step02_jets_a300.dat)
"$CC" $CFLAGS $INC_BREW -I"$ROOT/common" -I"$ROOT/step02_jets" \
  "$ROOT/step02_jets/cert_step02_jets_a300.c" -o "$TMPDIR_WORK/cert_step02_jets_a300" $LIB_BREW -lmpfr -lgmp
(cd "$ROOT" && "$TMPDIR_WORK/cert_step02_jets_a300" data/phi_a300_collar_coeffs.dat data/step02_jets_a300.dat data/step02_summary_a300.json)

# 5. Verify exact contiguity and domain coverage of all 602 cells in data/step02_jets_a300.dat in exact Q
PYTHONDONTWRITEBYTECODE=1 python3 -B - "$ROOT/data/step02_jets_a300.dat" << 'PY'
from fractions import Fraction as Q
import sys
rows = [l.split() for l in open(sys.argv[1]) if l.startswith("JET ")]
if len(rows) != 602:
    raise RuntimeError(f"Expected 602 JET rows, got {len(rows)}")
if Q(rows[0][1]) != Q(1, 20):
    raise RuntimeError(f"First cell does not start at 1/20: {rows[0][1]}")
if Q(rows[-1][2]) != Q(8, 1):
    raise RuntimeError(f"Last cell does not end at 8/1: {rows[-1][2]}")
for i in range(1, len(rows)):
    if Q(rows[i][1]) != Q(rows[i - 1][2]):
        raise RuntimeError(f"Contiguity gap between cell {i-1} and {i}")
print("STEP2_CONTIGUITY=PASS (602 contiguous closed cells covering [1/20, 8] with zero gaps)")
PY

# 6. Compile & run Clean-Room Step 1 & Step 3 MPFR-192 Certifier consuming fresh Step 2 output
"$CC" $CFLAGS $INC_BREW -I"$ROOT/common" \
  "$ROOT/step01_03_mpfr/cert_step01_03_a300.c" -o "$TMPDIR_WORK/cert_step01_03_a300" $LIB_BREW -lmpfr -lgmp
(cd "$ROOT" && "$TMPDIR_WORK/cert_step01_03_a300" data/step02_jets_a300.dat data/step01_03_summary_a300.json)

echo "ALL_PHASE1_A300_CLEANROOM_CHECKS_PASSED=TRUE"
