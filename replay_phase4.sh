#!/usr/bin/env bash
# Clean-Room a = 1/300 Phase 1 to Phase 4 End-to-End Verification Replay.
#
# Modes:
#   bash replay_phase4.sh               # Replays Phases 1-3, AST/hygiene audit across all
#                                       # code files, all Phase 4 exact-Q proofs (normal & -OO),
#                                       # compiles cert_step07_09_model_a300 & runs live Pole 6
#                                       # smoke check against certified step07_09_model_a300.dat,
#                                       # compiles & runs full cert_step10_14_kappa_a300, and
#                                       # runs independent exact-Q contract & Banach gate audit.
#   bash replay_phase4.sh --full-step07 # Also regenerates all 21 Step 7 pole-kind jobs + Steps 8-9
#                                       # (~63 min on 12 threads) from scratch.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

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

echo "=== Clean-Room a = 1/300 Phase 1 + Phase 2 + Phase 3 + Phase 4 Verification Replay ==="
echo "Root: $ROOT (full_step07=$FULL_STEP07, threads=$THREADS)"

# 1. Run full Phase 1 + Phase 2 + Phase 3 clean-room replay
bash "$ROOT/replay_phase3.sh"

# 2. Repository hygiene & AST purity audit across ALL .py, .c, and .h files in cleanroom
PYTHONDONTWRITEBYTECODE=1 python3 -B - "$ROOT" << 'PY'
import ast, pathlib, sys

root = pathlib.Path(sys.argv[1])
forbidden_mods = {"numpy", "scipy", "sympy", "mpmath", "flint"}

pycaches = list(root.rglob("__pycache__"))
if pycaches:
    raise RuntimeError(f"Forbidden __pycache__ found: {pycaches}")

npz_files = list(root.rglob("*.npz"))
if npz_files:
    raise RuntimeError(f"Forbidden .npz blob found: {npz_files}")

code_files = sorted(
    [p for ext in ("*.py", "*.c", "*.h") for p in root.rglob(ext) if "build" not in p.parts]
)
for p in code_files:
    n_lines = len(p.read_text(encoding="utf-8").splitlines())
    if n_lines >= 800:
        raise RuntimeError(f"Module exceeds < 800 line limit: {p.relative_to(root)} has {n_lines} lines")

py_scripts = sorted([p for p in root.rglob("*.py") if "build" not in p.parts])
if len(py_scripts) < 9:
    raise RuntimeError(f"Expected >= 9 exact-Q Python modules, got {len(py_scripts)}")

for p in py_scripts:
    tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise RuntimeError(f"Forbidden bare assert in {p.relative_to(root)}:{node.lineno}")
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise RuntimeError(f"Forbidden float literal in {p.relative_to(root)}:{node.lineno}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            raise RuntimeError(f"Forbidden float() call in {p.relative_to(root)}:{node.lineno}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in forbidden_mods:
                    raise RuntimeError(f"Forbidden import {alias.name} in {p.relative_to(root)}:{node.lineno}")
        if isinstance(node, ast.ImportFrom) and node.module and node.module.split(".")[0] in forbidden_mods:
            raise RuntimeError(f"Forbidden import {node.module} in {p.relative_to(root)}:{node.lineno}")

print(
    f"PHASE4_HYGIENE_AND_AST_PURITY=PASS "
    f"({len(code_files)} code files all < 800 lines, {len(py_scripts)} exact-Q modules, 0 __pycache__, 0 .npz)"
)
PY

# 3. Run Phase 4 pure exact-Q proof scripts in both normal and -OO modes
for script in \
  "$ROOT/step06_09_core_model/test_step06_exact_a300.py" \
  "$ROOT/step06_09_core_model/test_step08_parametrix_exact_a300.py" \
  "$ROOT/step10_14_kappa/test_step10_exact_a300.py"; do
  PYTHONDONTWRITEBYTECODE=1 python3 -B "$script"
  PYTHONDONTWRITEBYTECODE=1 python3 -B -OO "$script"
done

# 4. Compile Phase 4 C11/MPFR-192 certifiers cleanly (zero -ffast-math, -Wall -Wextra -Werror)
CC="${CC:-clang}"
INC_FLAGS="-I$ROOT -I/opt/homebrew/include"
LIB_BREW="-L/opt/homebrew/lib"
CFLAGS="-std=c11 -D_POSIX_C_SOURCE=200809L -O3 -Wall -Wextra -Werror"

"$CC" $CFLAGS $INC_FLAGS "$ROOT/step06_09_core_model/cert_step07_09_model_a300.c" \
  -o "$TMPDIR_WORK/cert_step07_09_model_a300" $LIB_BREW -lmpfr -lgmp -lpthread -lm

"$CC" $CFLAGS $INC_FLAGS "$ROOT/step10_14_kappa/cert_step10_14_kappa_a300.c" \
  -o "$TMPDIR_WORK/cert_step10_14_kappa_a300" $LIB_BREW -lmpfr -lgmp -lm

if [[ "$FULL_STEP07" -eq 1 ]]; then
  (cd "$ROOT" && "$TMPDIR_WORK/cert_step07_09_model_a300" --threads "$THREADS")
else
  (cd "$ROOT" && "$TMPDIR_WORK/cert_step07_09_model_a300" --smoke-pole 6 --threads "$THREADS" | tee "$TMPDIR_WORK/s7_smoke.txt")
  grep -q "STEP07_SMOKE_CHECK=PASSED" "$TMPDIR_WORK/s7_smoke.txt"
fi

# 5. Execute full Steps 10-14 MPFR-192 + GMP exact-Q certifier (Steps 11, 10, 12, 13, 14)
(cd "$ROOT" && "$TMPDIR_WORK/cert_step10_14_kappa_a300")

# 6. Independent exact-Q contract, summand, four-zone cover, Banach fixed-point, and Stokes gauge audit
PYTHONDONTWRITEBYTECODE=1 python3 -B - "$ROOT" "$TMPDIR_WORK" << 'PY'
from fractions import Fraction as Q
import json, pathlib, re, sys

root = pathlib.Path(sys.argv[1])
tmpdir = pathlib.Path(sys.argv[2])

def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"PHASE4_AUDIT_FAIL: {msg}")

def load_kv(path: pathlib.Path) -> dict[str, str]:
    kv: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.strip().split()
        if not parts:
            continue
        require(len(parts) == 2 and parts[0] not in kv, f"Malformed/duplicate line in {path}: {line!r}")
        kv[parts[0]] = parts[1]
    return kv

kv79 = load_kv(root / "data/step07_09_model_a300.dat")
kv14 = load_kv(root / "data/step06_14_kappa_a300.dat")
kv04 = load_kv(root / "data/step04_trial_a300.dat")
kv05 = load_kv(root / "data/step05_plain_a300.dat")
j06 = json.loads((root / "data/step06_exact_a300.json").read_text(encoding="utf-8"))
j13 = json.loads((root / "data/step01_03_summary_a300.json").read_text(encoding="utf-8"))
j79 = json.loads((root / "data/step07_09_summary_a300.json").read_text(encoding="utf-8"))
j14 = json.loads((root / "data/step06_14_summary_a300.json").read_text(encoding="utf-8"))

# Verify smoke-pole 6 live certification against pinned Step 7 output if run in smoke mode.
# Exact MPFR energy (18.6298536966) is platform-invariant; double-precision search proposals for
# `col` may vary by O(1e-8) across CPU FMA contraction / OS libm implementations while every
# accepted `row` remains a rigorous outward-rounded MPFR upper bound strictly below POLE_6_N_Q.
smoke_file = tmpdir / "s7_smoke.txt"
if smoke_file.exists():
    txt = smoke_file.read_text(encoding="utf-8")
    me = re.search(r"energy=([0-9]+\.[0-9]+)", txt)
    mr = re.search(r"row=([0-9]+\.[0-9]+)", txt)
    require(me is not None and mr is not None, "Could not parse smoke energy/row from s7_smoke.txt")
    smoke_energy = Q(me.group(1))
    smoke_row = Q(mr.group(1))
    want_k0 = Q(j79["poles"][6]["kind0"])
    pole6_n = Q(kv79["POLE_6_N_Q"])
    require(smoke_energy == Q("18.6298536966"),
            f"Smoke MPFR energy {smoke_energy} != 18.6298536966")
    require(Q(0) < smoke_row < pole6_n and abs(smoke_row - want_k0) <= Q(1, 10**6),
            f"Smoke row {smoke_row} failed parity/soundness vs pinned Pole 6 kind0 {want_k0} (POLE_6_N_Q={pole6_n})")

# Zero archived receipts & R9 == 0
require(j79["archived_receipts_used"] == 0, "step07_09 archived_receipts_used != 0")
require(j14["archived_receipts_used"] == 0, "step06_14 archived_receipts_used != 0")
require(Q(j14["R9"]) == Q(0), f"R9 != 0: {j14['R9']}")

# Exact 18-key contract match against contracts/step06_14_contract.md
want_keys = {
    "A_SCALE", "S_CHORD", "SINGLET_COST_Q",
    "PT_CORE_Q", "PT_LOW_Q", "PT_ADJ_Q", "PT_FAR_Q",
    "PAIR_CORE_Q", "PAIR_LOW_Q", "PAIR_ADJ_Q", "PAIR_FAR_Q",
    "KAPPA_P_Q", "KAPPA_H_Q", "KAPPA_Q",
    "WITNESS_R_Q", "BANACH_L_Q", "BANACH_MARGIN_Q", "BANACH_SLOPE_Q",
}
require(set(kv14.keys()) == want_keys, f"Contract key mismatch: {sorted(kv14.keys())}")
require(Q(kv14["A_SCALE"]) == Q(1, 300), "A_SCALE != 1/300")
require(Q(kv14["S_CHORD"]) == Q(1, 12000), "S_CHORD != 1/12000")

# Raw dyadic Step 7-9 bounds <= 12-decimal ceilings in core_summands_q
cs = j14["core_summands_q"]
require(Q(kv79["X_MODEL_CORE_Q"]) <= Q(cs["X_MODEL_CORE_Q"]), "X_MODEL_CORE_Q ceiling failed")
require(Q(kv79["PAIR_MODEL_CORE_Q"]) <= Q(cs["PAIR_MODEL_CORE_Q"]), "PAIR_MODEL_CORE_Q ceiling failed")
require(Q(kv79["BETA_BALL_PT_Q"]) <= Q(cs["BETA_BALL_PT_Q"]), "BETA_BALL_PT_Q ceiling failed")
require(Q(kv79["BETA_BALL_PR_Q"]) <= Q(cs["BETA_BALL_PR_Q"]), "BETA_BALL_PR_Q ceiling failed")

# Exact 4-summand core equality (zero region/padding allowances)
pt_core_sum = (
    Q(cs["X_MODEL_CORE_Q"]) + Q(cs["PRICE_CORE_Q"])
    + Q(j06["CORE_LOCAL_DIFF_PT_Q"]) + Q(cs["BETA_BALL_PT_Q"])
)
pair_core_sum = (
    Q(cs["PAIR_MODEL_CORE_Q"]) + Q(cs["PAIR_EXT_CORE_Q"])
    + Q(j06["CORE_LOCAL_DIFF_PR_Q"]) + Q(cs["BETA_BALL_PR_Q"])
)
require(pt_core_sum == Q(kv14["PT_CORE_Q"]), "PT_CORE_Q != exact 4-summand sum")
require(pair_core_sum == Q(kv14["PAIR_CORE_Q"]), "PAIR_CORE_Q != exact 4-summand sum")

# Four-zone suprema and global kappa assembly
kp = max(Q(kv14["PT_CORE_Q"]), Q(kv14["PT_LOW_Q"]), Q(kv14["PT_ADJ_Q"]), Q(kv14["PT_FAR_Q"]))
kh = max(Q(kv14["PAIR_CORE_Q"]), Q(kv14["PAIR_LOW_Q"]), Q(kv14["PAIR_ADJ_Q"]), Q(kv14["PAIR_FAR_Q"]))
gl_base = Q(j06["GLOBAL_LOCAL_BASE_Q"])
singlet = Q(kv14["SINGLET_COST_Q"])
gl_id = Q(j06["GLOBAL_LOCAL_ID_Q"])
hcol = Q(j06["HOLDER_COLUMN_Q"])
require(singlet == Q(j06["SINGLET_COST_Q"]), "SINGLET_COST_Q mismatch")
require(gl_base + singlet <= gl_id, "GLOBAL_LOCAL_BASE_Q + SINGLET_COST_Q > GLOBAL_LOCAL_ID_Q")
require(kp == Q(kv14["KAPPA_P_Q"]), "KAPPA_P_Q mismatch")
require(kh == Q(kv14["KAPPA_H_Q"]), "KAPPA_H_Q mismatch")
kappa = max(hcol, gl_id + kp + kh)
require(kappa == Q(kv14["KAPPA_Q"]), "KAPPA_Q mismatch")

# Exact Banach contraction gate & Stokes gauge gate (both for H3 = 15/1 and conservative 1086141/40000)
s = Q(1, 12000)
w = Q(kv04["W_EXACT_Q"])
d0 = Q(kv04["D0_CERT_Q"])
k_tot = Q(kv05["K_TOTAL_Q"])
L = w + k_tot * d0
require(L == Q(kv14["BANACH_L_Q"]), "BANACH_L_Q mismatch")

c_paid = Q(3448027, 1000000)
require(c_paid * c_paid > Q(107, 9) and Q(j13["step1_c_ceil"]) <= c_paid, "c_paid soundness")
beta = Q(j13["step1_beta_min_q"])
h3 = Q(j13["step1_H3_cap_q"])
require(h3 == Q(15, 1), "H3_cap_q == 15/1")
r = Q(kv14["WITNESS_R_Q"])
require(r > Q(0) and r + s * beta < Q(1, 100), "positivity ball r + s*beta < 1/100")

a0 = c_paid + s * h3 * beta
b0 = Q(5, 8) * h3
margin = r - L - (kappa / Q(2)) * (a0 + b0 * r) * r * r
slope = kappa * (a0 + b0 * r) * r
require(margin == Q(kv14["BANACH_MARGIN_Q"]) and margin > Q(0), "BANACH_MARGIN_Q > 0")
require(slope == Q(kv14["BANACH_SLOPE_Q"]) and slope < Q(1), "BANACH_SLOPE_Q < 1")

# Verify conservative H3 = 1086141/40000 ALSO passes at the same witness radius r = 1/1250
h3_cons = Q(1086141, 40000)
a0_cons = c_paid + s * h3_cons * beta
b0_cons = Q(5, 8) * h3_cons
require(r - L - (kappa / Q(2)) * (a0_cons + b0_cons * r) * r * r > Q(0), "Conservative H3 self-map")
require(kappa * (a0_cons + b0_cons * r) * r < Q(1), "Conservative H3 contraction")

# Section 6 Stokes gauge-removal strict rational inequality
q2_lo, q3_lo = Q(1414, 1000), Q(1732, 1000)
require(q2_lo * q2_lo < Q(2) and q3_lo * q3_lo < Q(3), "q2, q3 lower bounds")
require(r < q3_lo and r < q2_lo * (q3_lo - r), "Stokes gauge removal failed")

k_ceil = (kappa.numerator * 10**6 + kappa.denominator - 1) // kappa.denominator
s_ceil = (slope.numerator * 10**6 + slope.denominator - 1) // slope.denominator
m_floor = (margin.numerator * 10**9) // margin.denominator
print(
    f"STEP06_14_CONTRACT_AND_BANACH_AUDIT=PASS "
    f"(KAPPA<={k_ceil // 10**6}.{k_ceil % 10**6:06d}, "
    f"R={r}, MARGIN>=0.{m_floor:09d}, SLOPE<=0.{s_ceil:06d} < 1, R9=0, receipts=0)"
)
PY

echo "ALL_PHASE1_TO_PHASE4_A300_CLEANROOM_CHECKS_PASSED=TRUE"
