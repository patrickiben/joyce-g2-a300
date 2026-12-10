#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

echo "=== Clean-Room a = 1/300 Phase 1 + Phase 2 End-to-End Verification Replay ==="
echo "Root: $ROOT"

# 1. Run full Phase 1 clean-room replay (rebuilds fresh data/step02_jets_a300.dat and data/step01_03_summary_a300.json)
bash "$ROOT/replay_phase1.sh"

# 2. AST purity audit across ALL Python modules in step01_03_exact/ and step04_trial/
PYTHONDONTWRITEBYTECODE=1 python3 -B - "$ROOT" << 'PY'
import ast, pathlib, sys
root = pathlib.Path(sys.argv[1])
forbidden_mods = {"numpy", "scipy", "sympy", "mpmath"}
scripts = sorted(list((root / "step01_03_exact").glob("*.py")) + list((root / "step04_trial").glob("*.py")))
if len(scripts) < 3:
    raise RuntimeError(f"Expected >= 3 exact-Q Python scripts, got {len(scripts)}")
for p in scripts:
    tree = ast.parse(p.read_text(), filename=str(p))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise RuntimeError(f"Forbidden bare assert in {p.name}:{node.lineno}")
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise RuntimeError(f"Forbidden float literal in {p.name}:{node.lineno}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            raise RuntimeError(f"Forbidden float() call in {p.name}:{node.lineno}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in forbidden_mods:
                    raise RuntimeError(f"Forbidden import {alias.name} in {p.name}:{node.lineno}")
        if isinstance(node, ast.ImportFrom) and node.module and node.module.split(".")[0] in forbidden_mods:
            raise RuntimeError(f"Forbidden import {node.module} in {p.name}:{node.lineno}")
print(f"PHASE2_AST_PURITY=PASS ({len(scripts)} Python scripts: 0 bare assert, 0 float, 0 CAS import)")
PY

# 3. Run Phase 2 / Step 4 pure exact-Q algebraic proofs
PYTHONDONTWRITEBYTECODE=1 python3 -B "$ROOT/step04_trial/test_step04_identities_exact.py"

# 4. Compile & run Clean-Room Step 4 MPFR-192 Zero-Trial & Defect Certifier
CC="${CC:-clang}"
INC_BREW="-I/opt/homebrew/include"
LIB_BREW="-L/opt/homebrew/lib"
CFLAGS="-std=c11 -D_POSIX_C_SOURCE=200809L -O3 -Wall -Wextra -Werror"

"$CC" $CFLAGS $INC_BREW -I"$ROOT/common" -I"$ROOT/step02_jets" \
  "$ROOT/step04_trial/cert_step04_trial_a300.c" -o "$TMPDIR_WORK/cert_step04_trial_a300" $LIB_BREW -lmpfr -lgmp
(cd "$ROOT" && "$TMPDIR_WORK/cert_step04_trial_a300" \
  data/phi_a300_collar_coeffs.dat data/step02_jets_a300.dat data/step04_trial_a300.dat data/step04_summary_a300.json)

# 5. Exact-Q contract verification of data/step04_trial_a300.dat against contracts/step04_contract.md
PYTHONDONTWRITEBYTECODE=1 python3 -B - "$ROOT/data/step04_trial_a300.dat" << 'PY'
from fractions import Fraction as Q
import sys

kv = {}
with open(sys.argv[1], "r", encoding="utf-8") as fp:
    for line in fp:
        parts = line.strip().split()
        if not parts:
            continue
        if len(parts) != 2 or parts[0] in kv:
            raise RuntimeError(f"Malformed or duplicate line in step04_trial_a300.dat: {line!r}")
        kv[parts[0]] = parts[1]

want_keys = {
    "A_SCALE", "TRIAL_KIND", "W_EXACT_Q", "D0_CERT_Q", "D0_CAP_Q",
    "STRATUM_CORE_Q", "STRATUM_COLLAR_Q", "STRATUM_OUTER_TUBE_Q", "STRATUM_FAR_EXT_Q",
}
if set(kv.keys()) != want_keys:
    raise RuntimeError(f"Step 4 contract key mismatch: got {sorted(kv.keys())}, want {sorted(want_keys)}")
if Q(kv["A_SCALE"]) != Q(1, 300):
    raise RuntimeError(f"A_SCALE != 1/300: {kv['A_SCALE']}")
if kv["TRIAL_KIND"] != "ZERO_SMOOTH_EXACT":
    raise RuntimeError(f"TRIAL_KIND != ZERO_SMOOTH_EXACT: {kv['TRIAL_KIND']}")
if Q(kv["W_EXACT_Q"]) != Q(0, 1) or Q(kv["STRATUM_CORE_Q"]) != Q(0, 1):
    raise RuntimeError("W_EXACT_Q and STRATUM_CORE_Q must be 0/1")
d0 = Q(kv["D0_CERT_Q"])
cap = Q(kv["D0_CAP_Q"])
s_max = max(Q(kv["STRATUM_CORE_Q"]), Q(kv["STRATUM_COLLAR_Q"]), Q(kv["STRATUM_OUTER_TUBE_Q"]), Q(kv["STRATUM_FAR_EXT_Q"]))
if not (Q(0) < s_max <= d0 <= cap == Q(3, 100000)):
    raise RuntimeError(f"Contract inequality failure: s_max={s_max}, d0={d0}, cap={cap}")
print(f"STEP4_CONTRACT_AUDIT=PASS (W=0/1, D0_CERT_Q={d0} <= 3/100000)")
PY

echo "ALL_PHASE1_AND_PHASE2_A300_CLEANROOM_CHECKS_PASSED=TRUE"
