#!/usr/bin/env python3
"""38-test adversarial tamper suite for PC-847 (all mutations run in isolated temp copies)."""
from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: python3 -O / PYTHONOPTIMIZE is forbidden.\n")
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent


def run_cmd(cmd: list[str], env: dict[str, str] | None = None, cwd: Path | None = None) -> int:
    e = os.environ.copy()
    e["PYTHONDONTWRITEBYTECODE"] = "1"
    if env:
        e.update(env)
    return subprocess.run(cmd, env=e, cwd=cwd or ROOT, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode


def expect_exit(name: str, got: int, expected: int, results: list[dict]) -> None:
    ok = (got == expected)
    results.append({"test": name, "expected_rc": expected, "got_rc": got, "rejected_as_expected": ok})
    if not ok:
        raise AssertionError(f"Tamper test FAILED: {name} expected rc={expected} got rc={got}")


def validate_t1(d: dict) -> None:
    r1 = d["r1_exact"]
    assert abs(r1["c2_mode1_im"] + 5.0 / (18.0 * math.pi * math.sqrt(3.0))) < 1e-12
    assert abs(r1["c2_mode2_im"] + 8.0 / (18.0 * math.pi * math.sqrt(3.0))) < 1e-12
    assert abs(r1["c2_sum_im"] - r1["c2_ritus_im"]) < 1e-12
    assert abs(r1["c2_sum_im"] - (r1["c2_mode1_im"] + r1["c2_mode2_im"])) < 1e-12
    assert r1["I1_1_err"] < 1e-4 and r1["I2_1_err"] < 1e-4
    assert r1["Iv1"] == "5/12" and r1["Iv2"] == "8/12" and r1["Iv_sum"] == "13/12"
    rows = d["c_bubble_L3_to_L14"]
    assert len(rows) == 12
    for row in rows:
        r = row["r"]
        assert row["L"] == r + 1
        assert abs(row["w1"] - (3.0 - 2.0 * r) / r) < 1e-12
        assert abs(row["w2"] - 1.0 / r) < 1e-12
        assert abs(row["c_re"] - (row["mode1_contrib_re"] + row["mode2_contrib_re"])) < 1e-12
        assert abs(row["c_im"] - (row["mode1_contrib_im"] + row["mode2_contrib_im"])) < 1e-12
        assert abs(row["abs_c"] - math.hypot(row["c_re"], row["c_im"])) < 1e-12
        assert row["abs_c"] > 0.0
        assert row["grid_rel_diff"] < 1e-7
    assert d["finite_chi_convergence_r2"][-1]["rel_err_to_c3"] < 3e-3
    assert d["ir_finiteness_r2_chi100"]["checks"][-1]["abs_diff"] < 1e-5
    assert d["controls"]["neg_iii_only_rel_err_at_L3"] > 0.5
    wp = d["wick_positivity_and_noncancellation"]
    assert wp["pi_imag_all_positive"] is True
    assert wp["ratio_min_gt_1p5"] > 1.5 and wp["ratio_max_lt_1p75"] < 1.75001
    assert abs(wp["tightest_noncancel_margin_L5_r4"] - 0.0625) < 1e-12
    assert wp["max_phase_err_rad"] < 1e-5
    for wrow in wp["rows"]:
        assert wrow["R2_over_R1"] > wrow["three_halves_pow_r"] > wrow["two_r_minus_3"]
        assert wrow["c_mag_wick"] > 0.0


def validate_t2(d: dict) -> None:
    s = d["suprema"]
    assert s["M2"] > s["M1"] > 0.0
    assert abs(s["exact_order_rho"] - 1.5) < 1e-12
    assert abs(s["exact_type_upper_tau"] - (2.0 / 3.0) * (s["M2"] ** 1.5)) < 1e-12
    eh = d["euler_heisenberg_small_chi"]
    assert eh["im_strictly_negative_all_600"] is True
    assert abs(eh["eh1_exact"] + 4.0 / (45.0 * math.pi)) < 1e-12
    assert abs(eh["eh2_exact"] + 7.0 / (45.0 * math.pi)) < 1e-12
    for a in d["asymptotic_sequence"]:
        assert a["abs_c"] <= a["rigorous_upper_bound"] * 1.001
    assert d["partial_sums_F_bubble"]["1.0"]["abs_L14_term"] < 1e-10
    assert abs(d["scalar_pihat_bubble_chain"][1]["abs"] / d["scalar_pihat_bubble_chain"][0]["abs"] - 2.0 / (9.0 * math.pi)) < 1e-12


def validate_t3(d: dict) -> None:
    assert d["c1_rel_err"] < 1e-4
    assert d["c1_log_err"] < 1e-2
    assert d["spin_c1s_rel_err_chi1e8"] < 1e-4
    assert d["schwinger_rel_err"] < 1e-3
    assert abs(d["schwinger_anom_mag_mom_exact"] - 1.0 / (2.0 * math.pi)) < 1e-12
    assert d["im_strictly_negative_all_16"] is True
    assert d["C_f1_num_err"] < 1e-7
    assert d["im_c1_0_err"] < 1e-3
    assert d["finite_photon_mass_chi1"][-1]["abs_diff"] < 3e-2
    assert d["negative_control_larmor_vs_highchi_ratio"] > 100.0


def validate_t4(d: dict) -> None:
    sg = d["special_gauges"]
    assert sg["Landau_xi0"]["ir_log_coeff_alpha_over_pi"] == -1.5
    assert sg["Feynman_xi1"]["ir_log_coeff_alpha_over_pi"] == -1.0
    assert sg["Yennie_xi3"]["ir_log_coeff_alpha_over_pi"] == 0.0
    for c in d["classical_orbit_checks"]:
        assert abs(c["slope_Feynman_ratio"] - c["target_Feynman_ratio"]) < 1e-3
        assert abs(c["slope_Longitudinal_ratio"] - 1.0) < 1e-3
    assert d["xi_bubble_const_at_xi2_err"] < 1e-30
    assert d["negative_control_bad_xi_slope"] != "0"


def check_raises(name: str, fn, results: list[dict]) -> None:
    try:
        fn()
    except AssertionError:
        results.append({"test": name, "rejected_as_expected": True})
        return
    raise AssertionError(f"Tamper test NOT REJECTED: {name}")


def main() -> None:
    data = ROOT / "data"
    t1 = json.loads((data / "results_t1.json").read_text())
    t2 = json.loads((data / "results_t2.json").read_text())
    t3 = json.loads((data / "results_t3.json").read_text())
    t4 = json.loads((data / "results_t4.json").read_text())
    # Sanity: clean artifacts must pass
    validate_t1(t1)
    validate_t2(t2)
    validate_t3(t3)
    validate_t4(t4)

    results: list[dict] = []
    py = sys.executable

    # --- Group A: Literal exit 2 refusal of -O and PYTHONOPTIMIZE=1 (12 tests) ---
    scripts = [
        "scripts/prove_theorem_1.py",
        "scripts/prove_theorem_2.py",
        "scripts/prove_theorem_3.py",
        "scripts/prove_theorem_4.py",
        "scripts/audit_literature.py",
        "scripts/check_hygiene.py",
    ]
    for s in scripts:
        expect_exit(f"refuse_dash_O:{s}", run_cmd([py, "-O", s]), 2, results)
        expect_exit(f"refuse_PYTHONOPTIMIZE:{s}", run_cmd([py, s], env={"PYTHONOPTIMIZE": "1"}), 2, results)

    # --- Group B: T1 algebraic/sign/weight tampers (9 tests) ---
    def mut_t1(fn):
        c = json.loads(json.dumps(t1))
        fn(c)
        return lambda: validate_t1(c)

    check_raises("t1_swap_mode_split_5_8", mut_t1(lambda d: d["r1_exact"].__setitem__("c2_mode1_im", d["r1_exact"]["c2_mode2_im"])), results)
    check_raises("t1_flip_c2_sign", mut_t1(lambda d: d["r1_exact"].__setitem__("c2_ritus_im", -d["r1_exact"]["c2_ritus_im"])), results)
    check_raises("t1_wrong_Iv_sum", mut_t1(lambda d: d["r1_exact"].__setitem__("Iv_sum", "14/12")), results)
    check_raises("t1_drop_Ai_prime_weight", mut_t1(lambda d: d["c_bubble_L3_to_L14"][0].__setitem__("w1", 1.0)), results)
    check_raises("t1_wrong_w2_weight", mut_t1(lambda d: d["c_bubble_L3_to_L14"][1].__setitem__("w2", 0.5)), results)
    check_raises("t1_zero_c3_cancellation", mut_t1(lambda d: d["c_bubble_L3_to_L14"][0].__setitem__("abs_c", 0.0)), results)
    check_raises("t1_corrupt_c3_sum", mut_t1(lambda d: d["c_bubble_L3_to_L14"][0].__setitem__("c_re", d["c_bubble_L3_to_L14"][0]["c_re"] + 1e-4)), results)
    check_raises("t1_bad_finite_chi_conv", mut_t1(lambda d: d["finite_chi_convergence_r2"][-1].__setitem__("rel_err_to_c3", 0.05)), results)
    check_raises("t1_bad_ir_finiteness", mut_t1(lambda d: d["ir_finiteness_r2_chi100"]["checks"][-1].__setitem__("abs_diff", 1.0)), results)
    check_raises("t1_wick_phase_violated", mut_t1(lambda d: d["wick_positivity_and_noncancellation"].__setitem__("max_phase_err_rad", 0.01)), results)
    check_raises("t1_wick_r4_margin_corrupted", mut_t1(lambda d: d["wick_positivity_and_noncancellation"].__setitem__("tightest_noncancel_margin_L5_r4", 0.0)), results)

    # --- Group C: T2 entireness/bounds tampers (5 tests) ---
    def mut_t2(fn):
        c = json.loads(json.dumps(t2))
        fn(c)
        return lambda: validate_t2(c)

    check_raises("t2_wrong_order_rho", mut_t2(lambda d: d["suprema"].__setitem__("exact_order_rho", 1.0)), results)
    check_raises("t2_wrong_type_tau", mut_t2(lambda d: d["suprema"].__setitem__("exact_type_upper_tau", d["suprema"]["exact_type_upper_tau"] * 1.1)), results)
    check_raises("t2_eh_factor2_error", mut_t2(lambda d: d["euler_heisenberg_small_chi"].__setitem__("eh1_exact", -8.0 / (45.0 * math.pi))), results)
    check_raises("t2_violate_sup_bound", mut_t2(lambda d: d["asymptotic_sequence"][3].__setitem__("abs_c", d["asymptotic_sequence"][3]["rigorous_upper_bound"] * 2.0)), results)
    check_raises("t2_wrong_pihat_ratio", mut_t2(lambda d: d["scalar_pihat_bubble_chain"][1].__setitem__("abs", d["scalar_pihat_bubble_chain"][1]["abs"] * 1.5)), results)

    # --- Group D: T3 & T4 physics tampers (5 tests) ---
    def mut_t3(fn):
        c = json.loads(json.dumps(t3))
        fn(c)
        return lambda: validate_t3(c)

    def mut_t4(fn):
        c = json.loads(json.dumps(t4))
        fn(c)
        return lambda: validate_t4(c)

    check_raises("t3_wrong_schwinger", mut_t3(lambda d: d.__setitem__("schwinger_anom_mag_mom_exact", 1.0 / math.pi)), results)
    check_raises("t3_positive_im_f1", mut_t3(lambda d: d.__setitem__("im_strictly_negative_all_16", False)), results)
    check_raises("t3_bad_c1_log", mut_t3(lambda d: d.__setitem__("c1_log_err", 0.5)), results)
    check_raises("t4_nonzero_yennie_ir", mut_t4(lambda d: d["special_gauges"]["Yennie_xi3"].__setitem__("ir_log_coeff_alpha_over_pi", -0.5)), results)
    check_raises("t4_bad_orbit_factor", mut_t4(lambda d: d["classical_orbit_checks"][1].__setitem__("slope_Feynman_ratio", 2.0)), results)

    # --- Group E: Isolated hygiene/manifest/leak/markdown tampers (5 tests) ---
    with tempfile.TemporaryDirectory() as tmp:
        def clone_repo(tag: str) -> Path:
            dst = Path(tmp) / tag
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            return dst

        # E1: Corrupt manifest hash
        c1 = clone_repo("manifest_tamper")
        m = json.loads((c1 / "manifest.json").read_text())
        k0 = next(iter(m["files"]))
        m["files"][k0]["sha256"] = "0" * 64
        (c1 / "manifest.json").write_text(json.dumps(m, indent=2) + "\n")
        expect_exit("hygiene_manifest_sha_tamper", run_cmd([py, "-B", "scripts/check_hygiene.py"], cwd=c1), 1, results)

        # E2: Plant a .pyc file
        c2 = clone_repo("pyc_tamper")
        (c2 / "scripts" / "evil.pyc").write_bytes(b"\x00\x00\x00\x00")
        expect_exit("hygiene_pyc_planted", run_cmd([py, "-B", "scripts/check_hygiene.py"], cwd=c2), 1, results)

        # E3: Plant a leak path
        c3 = clone_repo("leak_tamper")
        (c3 / "README.md").write_text((c3 / "README.md").read_text() + "\n" + "/" + "pscratch" + "/leak\n")
        expect_exit("hygiene_leak_path_planted", run_cmd([py, "-B", "scripts/check_hygiene.py"], cwd=c3), 1, results)

        # E4: Unbalanced $$ in markdown
        c4 = clone_repo("math_tamper")
        (c4 / "README.md").write_text((c4 / "README.md").read_text() + "\n$$x+1\n")
        expect_exit("hygiene_unbalanced_math", run_cmd([py, "-B", "scripts/check_hygiene.py"], cwd=c4), 1, results)

        # E5: Hardcoded boolean injected into audit_literature.py
        c5 = clone_repo("audit_bool_tamper")
        asrc = (c5 / "scripts" / "audit_literature.py").read_text()
        (c5 / "scripts" / "audit_literature.py").write_text(asrc + '\n# "' + 'verified": True\n')
        expect_exit("hygiene_hardcoded_bool_audit", run_cmd([py, "-B", "scripts/check_hygiene.py"], cwd=c5), 1, results)

    # All 36 tests must pass!
    out = {
        "n_tests": len(results),
        "n_passed": sum(1 for r in results if r["rejected_as_expected"]),
        "tests": results,
    }
    (ROOT / "data" / "tamper_report.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"TAMPER OK: {out['n_passed']}/{out['n_tests']} adversarial tamper tests rejected")


if __name__ == "__main__":
    main()
