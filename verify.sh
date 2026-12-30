#!/bin/bash
set -euo pipefail

# Refuse python3 -O / PYTHONOPTIMIZE with literal exit 2
if [ "${PYTHONOPTIMIZE:-}" != "" ] && [ "${PYTHONOPTIMIZE:-0}" != "0" ]; then
    echo "ERROR: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is forbidden." >&2
    exit 2
fi
for arg in "$@"; do
    if [ "$arg" = "-O" ] || [ "$arg" = "-OO" ]; then
        echo "ERROR: optimization flag $arg is forbidden." >&2
        exit 2
    fi
done

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONHASHSEED=0
export TZ=UTC
export LC_ALL=C
export SOURCE_DATE_EPOCH=0

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

PY="${PYTHON:-python3}"

# Ensure no stray __pycache__ / .pyc exist before starting
rm -rf scripts/__pycache__

echo "=== [1/7] Theorem 1 (all-order bubble-chain c_L, L=2 5:8 split, finite-chi & IR) ==="
"$PY" -sB scripts/prove_theorem_1.py

echo "=== [2/7] Theorem 2 (entireness rho=3/2, bounds, Pi-hat chain, MMF20 resummation) ==="
"$PY" -sB scripts/prove_theorem_2.py

echo "=== [3/7] Theorem 3 (1-loop exact high/low-chi, spin term, finite photon mass) ==="
"$PY" -sB scripts/prove_theorem_3.py

echo "=== [4/7] Theorem 4 (general R_xi gauge invariance & classical-orbit check) ==="
"$PY" -sB scripts/prove_theorem_4.py

echo "=== [5/7] Dynamic literature audit & figures ==="
"$PY" -sB scripts/audit_literature.py
"$PY" -sB scripts/make_figures.py

echo "=== [6/7] Independent zero-warning ISO C++17 cross-check ==="
TMPBIN="$(mktemp -t pc847_crosscheck.XXXXXX)"
trap 'rm -f "$TMPBIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o "$TMPBIN" cpp/crosscheck.cpp -lm
"$TMPBIN" > data/cpp_crosscheck.json
"$PY" -sB - <<'PY'
import json, math, sys
t1 = json.loads(open("data/results_t1.json").read())
t2 = json.loads(open("data/results_t2.json").read())
t3 = json.loads(open("data/results_t3.json").read())
cpp = json.loads(open("data/cpp_crosscheck.json").read())

# Compare c_L^{bubble} for L = 3..12 (r = 2..11)
max_c_rel = 0.0
for r_py, r_cpp in zip(t1["c_bubble_L3_to_L14"][:10], cpp["c_bubble"]):
    assert r_py["L"] == r_cpp["L"]
    d = math.hypot(r_py["c_re"] - r_cpp["c_re"], r_py["c_im"] - r_cpp["c_im"]) / r_py["abs_c"]
    max_c_rel = max(max_c_rel, d)

# Compare M1, M2 suprema
m1_rel = abs(t2["suprema"]["M1"] - cpp["M1_sup"][0]) / t2["suprema"]["M1"]
m2_rel = abs(t2["suprema"]["M2"] - cpp["M2_sup"][0]) / t2["suprema"]["M2"]

# Compare finite-chi r=2 convergence at chi=1e4
fc_py = [x for x in t1["finite_chi_convergence_r2"] if x["chi"] == 10000.0][0]
fc_cpp = [x for x in cpp["finite_chi_r2"] if x["chi"] == 10000.0][0]
fc_rel = math.hypot(fc_py["re"] - fc_cpp["re"], fc_py["im"] - fc_cpp["im"]) / math.hypot(fc_py["re"], fc_py["im"])

# Compare C_1^(III), C_2^(III)
c31_py = t2["mmf20_resummation_checks"]["C1_III"]
c32_py = t2["mmf20_resummation_checks"]["C2_III"]
c31_rel = math.hypot(c31_py[0] - cpp["C1_III"][0], c31_py[1] - cpp["C1_III"][1]) / math.hypot(*c31_py)
c32_rel = math.hypot(c32_py[0] - cpp["C2_III"][0], c32_py[1] - cpp["C2_III"][1]) / math.hypot(*c32_py)

# Compare 1-loop f_1(chi=100; 0)
f1_py = [x for x in t3["chi_scan"] if x["chi"] == 100.0][0]
f1_cpp = [x for x in cpp["f1_samples"] if x["chi"] == 100.0][0]
f1_rel = math.hypot(f1_py["f1_re"] - f1_cpp["re"], f1_py["f1_im"] - f1_cpp["im"]) / math.hypot(f1_py["f1_re"], f1_py["f1_im"])

# Compare C^(I)
audit = json.loads(open("data/audit_report.json").read())
ci_re = [x["computed"] for x in audit["checked_by_calculation"] if x["id"] == "AUD-19"][0]
ci_im = [x["computed"] for x in audit["checked_by_calculation"] if x["id"] == "AUD-20"][0]
ci_rel = math.hypot(ci_re - cpp["C_I"][0], ci_im - cpp["C_I"][1]) / math.hypot(ci_re, ci_im)

summary = {
    "max_cL_rel_diff_L3_L12": max_c_rel,
    "M1_sup_rel_diff": m1_rel,
    "M2_sup_rel_diff": m2_rel,
    "finite_chi_r2_1e4_rel_diff": fc_rel,
    "C1_III_rel_diff": c31_rel,
    "C2_III_rel_diff": c32_rel,
    "f1_chi100_rel_diff": f1_rel,
    "C_I_rel_diff": ci_rel,
    "mc_Iv": cpp["mc_Iv"],
}
open("data/cpp_comparison.json", "w").write(json.dumps(summary, indent=2) + "\n")
print(f"CPP_CROSSCHECK OK: cL={max_c_rel:.2e} M1={m1_rel:.2e} M2={m2_rel:.2e} "
      f"fc1e4={fc_rel:.2e} C1_III={c31_rel:.2e} C2_III={c32_rel:.2e} f1={f1_rel:.2e} C_I={ci_rel:.2e}")
assert max_c_rel < 1e-8 and m1_rel < 5e-4 and m2_rel < 5e-4 and fc_rel < 1e-4
assert c31_rel < 1e-4 and c32_rel < 1e-4 and f1_rel < 1e-6 and ci_rel < 2e-5
PY

echo "=== [7/7] Hygiene, manifest SHA-256, and 38-test tamper suite ==="
if [ "${WRITE_MANIFEST:-0}" = "1" ]; then
    "$PY" -sB scripts/check_hygiene.py --write-manifest
    "$PY" -sB scripts/tamper_test.py
    "$PY" -sB scripts/check_hygiene.py --write-manifest
    "$PY" -sB scripts/check_hygiene.py
else
    "$PY" -sB scripts/check_hygiene.py
    "$PY" -sB scripts/tamper_test.py
    "$PY" -sB scripts/check_hygiene.py
fi
echo "VERIFY_SH_PASS"
