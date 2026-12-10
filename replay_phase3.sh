#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

echo "=== Clean-Room a = 1/300 Phase 1 + Phase 2 + Phase 3 End-to-End Verification Replay ==="
echo "Root: $ROOT"

# 1. Run full Phase 1 + Phase 2 clean-room replay (rebuilds fresh Step 2, Step 3, and Step 4 data)
bash "$ROOT/replay_phase2.sh"

# 2. Repository hygiene & AST purity audit across ALL Python, C, header, and Markdown files
PYTHONDONTWRITEBYTECODE=1 python3 -B - "$ROOT" << 'PY'
import ast, pathlib, sys

root = pathlib.Path(sys.argv[1])
forbidden_mods = {"numpy", "scipy", "sympy", "mpmath", "flint"}

# Check zero __pycache__ directories inside cleanroom root
pycaches = list(root.rglob("__pycache__"))
if pycaches:
    raise RuntimeError(f"Forbidden __pycache__ found: {pycaches}")

# Check modular < 800 line limit across all .py, .c, and .h files
code_files = sorted(
    [p for ext in ("*.py", "*.c", "*.h") for p in root.rglob(ext) if "build" not in p.parts]
)
for p in code_files:
    n_lines = len(p.read_text(encoding="utf-8").splitlines())
    if n_lines >= 800:
        raise RuntimeError(f"Module exceeds < 800 line limit: {p.relative_to(root)} has {n_lines} lines")

# Check AST purity across all exact-Q Python scripts
py_scripts = sorted(
    list((root / "step01_03_exact").glob("*.py"))
    + list((root / "step04_trial").glob("*.py"))
    + list((root / "step05_plain").glob("*.py"))
)
if len(py_scripts) < 4:
    raise RuntimeError(f"Expected >= 4 exact-Q Python scripts, got {len(py_scripts)}")

for p in py_scripts:
    tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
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

print(
    f"PHASE3_HYGIENE_AND_AST_PURITY=PASS "
    f"({len(code_files)} code files all < 800 lines, {len(py_scripts)} exact-Q scripts, 0 __pycache__)"
)
PY

# 3. Run Phase 3 / Step 5 pure exact-Q algebraic & Bernstein positivity proofs (normal and -OO modes)
PYTHONDONTWRITEBYTECODE=1 python3 -B "$ROOT/step05_plain/test_step05_exact.py"
PYTHONDONTWRITEBYTECODE=1 python3 -B -OO "$ROOT/step05_plain/test_step05_exact.py"

# 4. Compile & run Clean-Room Step 5 MPFR-192 Plain-Inverse Certifier (zero -ffast-math)
CC="${CC:-clang}"
INC_BREW="-I/opt/homebrew/include"
LIB_BREW="-L/opt/homebrew/lib"
CFLAGS="-std=c11 -D_POSIX_C_SOURCE=200809L -O3 -Wall -Wextra -Werror"

"$CC" $CFLAGS $INC_BREW "$ROOT/step05_plain/cert_step05_plain_a300.c" \
  -o "$TMPDIR_WORK/cert_step05_plain_a300" $LIB_BREW -lmpfr -lgmp
(cd "$ROOT" && "$TMPDIR_WORK/cert_step05_plain_a300")

# 5. Exact-Q contract verification of data/step05_plain_a300.dat against contracts/step05_contract.md
PYTHONDONTWRITEBYTECODE=1 python3 -B - "$ROOT/data/step05_plain_a300.dat" "$ROOT/data/step04_trial_a300.dat" << 'PY'
from fractions import Fraction as Q
import sys

def load_kv(path):
    kv = {}
    with open(path, "r", encoding="utf-8") as fp:
        for line in fp:
            parts = line.strip().split()
            if not parts:
                continue
            if len(parts) != 2 or parts[0] in kv:
                raise RuntimeError(f"Malformed or duplicate line in {path}: {line!r}")
            kv[parts[0]] = parts[1]
    return kv

kv5 = load_kv(sys.argv[1])
kv4 = load_kv(sys.argv[2])

want_keys = {
    "A_SCALE", "S_CHORD", "K_INF_Q", "K_HALF_Q", "K_TOTAL_Q",
    "T_FACE_Q", "Q0_MAX_Q", "Q1_MAX_Q",
    "PT_BOLT_Q", "PT_ANNULUS_Q", "PT_NONCORE_Q",
    "PAIR_CORE_Q", "PAIR_NONCORE_Q",
}
if set(kv5.keys()) != want_keys:
    raise RuntimeError(f"Step 5 contract key mismatch: got {sorted(kv5.keys())}, want {sorted(want_keys)}")
if Q(kv5["A_SCALE"]) != Q(1, 300):
    raise RuntimeError(f"A_SCALE != 1/300: {kv5['A_SCALE']}")
if Q(kv5["S_CHORD"]) != Q(1, 12000):
    raise RuntimeError(f"S_CHORD != 1/12000: {kv5['S_CHORD']}")

k_inf = Q(kv5["K_INF_Q"])
k_half = Q(kv5["K_HALF_Q"])
k_tot = Q(kv5["K_TOTAL_Q"])
pt_max = max(Q(kv5["PT_BOLT_Q"]), Q(kv5["PT_ANNULUS_Q"]), Q(kv5["PT_NONCORE_Q"]))
pair_max = max(Q(kv5["PAIR_CORE_Q"]), Q(kv5["PAIR_NONCORE_Q"]))
d0 = Q(kv4["D0_CERT_Q"])
banach_L = k_tot * d0

if not (Q(0) < pt_max < k_inf):
    raise RuntimeError(f"Point scaling-box strict inequality failed: pt_max={pt_max}, k_inf={k_inf}")
if not (Q(0) < pair_max < k_half):
    raise RuntimeError(f"Pair scaling-box strict inequality failed: pair_max={pair_max}, k_half={k_half}")
if k_inf + k_half != k_tot:
    raise RuntimeError(f"K_INF_Q + K_HALF_Q != K_TOTAL_Q: {k_inf} + {k_half} != {k_tot}")
if not (Q(0) < Q(kv5["T_FACE_Q"]) < Q(1, 1)):
    raise RuntimeError(f"Unexpected T_FACE_Q={kv5['T_FACE_Q']}")
if not (Q(0) < banach_L < Q(1, 2000)):
    raise RuntimeError(f"Banach linear step L = K * D0 out of range: {banach_L}")

banach_L_ceil_12 = (banach_L.numerator * 10**12 + banach_L.denominator - 1) // banach_L.denominator
print(
    f"STEP5_CONTRACT_AUDIT=PASS "
    f"(K_INF_Q={k_inf}, K_HALF_Q={k_half}, K_TOTAL_Q={k_tot}, "
    f"L=K*D0<=0.{banach_L_ceil_12:012d} < 1/2000)"
)
PY

echo "ALL_PHASE1_TO_PHASE3_A300_CLEANROOM_CHECKS_PASSED=TRUE"
