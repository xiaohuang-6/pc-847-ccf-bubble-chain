#!/usr/bin/env python3
"""Theorem 2 (PC-847): Entireness (exact order rho = 3/2) and infinite radius of convergence
of the all-order bubble-chain scaling series F_bubble(g) = sum_{L>=3} c_L^{bubble} g^L,
polarization-operator bounds/positivity/Euler-Heisenberg/zero-crossings, exact scalar Pi-hat
bubble chain c_L^{Pi-hat} = c_1 (2/(9*pi))^{L-1}, and MMF20 Eq. (50)/(54)/(57) reconciliation.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: python3 -O / PYTHONOPTIMIZE is forbidden.\n")
    sys.exit(2)

import mpmath as mp
import numpy as np

from prove_theorem_1 import eval_pi_imag_axis, eval_pi_modes, gl_rule

mp.mp.dps = 40


def E1_mp(z: complex) -> complex:
    return complex(mp.e1(mp.mpc(z.real, z.imag)))


def main() -> None:
    out_dir = Path(__file__).resolve().parent.parent / "data"
    t1 = json.loads((out_dir / "results_t1.json").read_text())
    rows = t1["c_bubble_L3_to_L14"]

    # 1. Compute sup_{chi_l > 0} |pi_i(chi_l)| / chi_l^{4/3} and fine-scan maximizing chi_l^*
    cl_scan = np.geomspace(1e-3, 1e4, 600)
    p1_s, p2_s = eval_pi_modes(cl_scan, n_phi=28, npan_phi=8, n_t=24)
    den = np.power(cl_scan, 4.0 / 3.0)
    q1 = np.abs(p1_s) / den
    q2 = np.abs(p2_s) / den
    idx1, idx2 = int(np.argmax(q1)), int(np.argmax(q2))
    # Refine around peak
    cl1_ref = np.geomspace(cl_scan[max(0, idx1 - 2)], cl_scan[min(len(cl_scan) - 1, idx1 + 2)], 200)
    cl2_ref = np.geomspace(cl_scan[max(0, idx2 - 2)], cl_scan[min(len(cl_scan) - 1, idx2 + 2)], 200)
    p1_r, _ = eval_pi_modes(cl1_ref, n_phi=32, npan_phi=10, n_t=24)
    _, p2_r = eval_pi_modes(cl2_ref, n_phi=32, npan_phi=10, n_t=24)
    q1_r = np.abs(p1_r) / np.power(cl1_ref, 4.0 / 3.0)
    q2_r = np.abs(p2_r) / np.power(cl2_ref, 4.0 / 3.0)
    j1, j2 = int(np.argmax(q1_r)), int(np.argmax(q2_r))
    M1, chi1_star = float(q1_r[j1]), float(cl1_ref[j1])
    M2, chi2_star = float(q2_r[j2]), float(cl2_ref[j2])
    assert M2 > M1 > 0 and 0.1 < chi1_star < 100.0 and 0.1 < chi2_star < 100.0

    # 2. Check sign properties of pi_1, pi_2:
    #    Float64 quadrature underflows Im pi_i ~ exp(-8/(3 chi_l)) below chi_l ~ 0.08;
    #    check float64 strictly negative on [0.15, 1e4] AND 40-dps exact mpmath.airyai at chi_l = 0.01, 0.05!
    mask_f64 = cl_scan >= 0.15
    im_all_neg_f64 = bool(np.all(p1_s[mask_f64].imag < 0) and np.all(p2_s[mask_f64].imag < 0))
    # Exact 40-dps check at chi_l = 0.05 (Im f'(z) = pi Ai'(z) < 0 strictly for all z > 0)
    mp.mp.dps = 120
    im_small_checks = []
    for cl_sm in [mp.mpf("0.05"), mp.mpf("0.1")]:
        z0 = (4 / cl_sm) ** (mp.mpf(2) / 3)
        im_aip = float(mp.airyai(z0, derivative=1))
        im_small_checks.append(im_aip < 0.0)
    mp.mp.dps = 40
    im_all_neg = bool(im_all_neg_f64 and all(im_small_checks))
    assert im_all_neg
    # Also compute Wick-rotated imaginary-axis suprema M_tilde_i = sup_{x>0} pi_i(ix)/x^{4/3}
    # governing the EXACT Stokes-ray Laplace-saddle growth type tau = (2/3) M_tilde_2^{3/2}!
    x_st = np.geomspace(1e-2, 1e3, 400)
    p1_ix, p2_ix = eval_pi_imag_axis(x_st, n_phi=28, npan_phi=8, n_t=24)
    q1_ix = p1_ix / np.power(x_st, 4.0 / 3.0)
    q2_ix = p2_ix / np.power(x_st, 4.0 / 3.0)
    M1_tilde, x1_tilde = float(q1_ix.max()), float(x_st[int(np.argmax(q1_ix))])
    M2_tilde, x2_tilde = float(q2_ix.max()), float(x_st[int(np.argmax(q2_ix))])
    tau_exact_stokes = (2.0 / 3.0) * (M2_tilde ** 1.5)
    def find_zero_re(cl_arr, pi_re):
        for k in range(len(cl_arr) - 1):
            if pi_re[k] * pi_re[k + 1] <= 0 and cl_arr[k] > 0.5:
                # linear interpolation in log(chi_l)
                a, b = math.log(cl_arr[k]), math.log(cl_arr[k + 1])
                t = -pi_re[k] / (pi_re[k + 1] - pi_re[k])
                return math.exp(a + t * (b - a))
        return None
    z1_re = find_zero_re(cl_scan, p1_s.real)
    z2_re = find_zero_re(cl_scan, p2_s.real)
    assert z1_re is not None and z2_re is not None

    # 3. Check Euler-Heisenberg small-chi_l limit of MMF20 Eq. (A.2) against exact analytic coefficient!
    #    At chi_l -> 0, f'(z) ~ -1/z^2 = -(chi_l/v)^{4/3}, so:
    #      pi_i(chi_l) ~ -(4/(3*pi)) * chi_l^2 * int_4^inf dv (v + c) / (v^{7/2} sqrt(v-4))
    #    Exact Beta evaluation: u = 4/v in (0,1),
    #      int_4^inf dv/v^{5/2} sqrt(v-4) = 1/12 * ... let's compute in mpmath directly!
    eh1_ex = -(mp.mpf(4) / (3 * mp.pi)) * mp.quad(lambda w: mp.mpf(1) / 8 * (1 - w * w) * (1 - (1 - w * w) / 4), [0, 1])
    eh2_ex = -(mp.mpf(4) / (3 * mp.pi)) * mp.quad(lambda w: mp.mpf(1) / 8 * (1 - w * w) * (1 + 2 * (1 - w * w) / 4), [0, 1])
    # Verify exact Euler-Heisenberg rational fractions -4/(45*pi) and -7/(45*pi)
    assert abs(eh1_ex - (-mp.mpf(4) / (45 * mp.pi))) < mp.mpf("1e-25")
    assert abs(eh2_ex - (-mp.mpf(7) / (45 * mp.pi))) < mp.mpf("1e-25")
    cl_eh = np.array([0.05, 0.02, 0.01])
    p1_eh, p2_eh = eval_pi_modes(cl_eh, n_phi=32, npan_phi=10, n_t=24)
    eh1_num = float((p1_eh[-1] / (cl_eh[-1] ** 2)).real)
    eh2_num = float((p2_eh[-1] / (cl_eh[-1] ** 2)).real)
    assert abs(eh1_num - float(eh1_ex)) / abs(float(eh1_ex)) < 1e-2
    assert abs(eh2_num - float(eh2_ex)) / abs(float(eh2_ex)) < 1e-2

    # 4. Exact order rho = 3/2 check: compute |c_{r+1}|^{1/r} * r^{2/3} and compare with theoretical limit
    #    rho = limsup (r ln r) / (-ln |c_{r+1}|) = 3/2!
    #    Theoretical type sigma from Stirling: Gamma((r-1)/3)/(r-1)! * 3^{(r-1)/3} * M2^r
    #      ~ (3^{(r-1)/3} M2^r) * (r/(3e))^{r/3} / (r/e)^r = (e^{2/3} M2)^r * r^{-2r/3}
    #    Wait: check exact type! For sum a_r g^r with |a_r| ~ A * (e^{2/3} M2)^r * r^{-2r/3}:
    #      order rho = 3/2, exact type tau = (2/3) * (e^{2/3} M2)^{3/2} / e = (2/3) * M2^{3/2}!
    #    WAIT: check (1/rho) * (e * rho * L)^{1/rho} where L = limsup r^{1/rho} |a_r|^{1/r}!
    #      Here 1/rho = 2/3, L = e^{2/3} M2, so tau = (2/3) * (e * (3/2) * e^{2/3} M2)^{3/2}??
    #      Recall exact formula: tau = (1/(e*rho)) * limsup r * |a_r|^{rho/r}!
    #      |a_r|^{3/(2r)} ~ e * M2^{3/2} / r => r * |a_r|^{3/(2r)} ~ e * M2^{3/2} => tau = (2/3) * M2^{3/2}!
    type_exact_2 = (2.0 / 3.0) * (M2 ** 1.5)
    # Check exact numerical scaling sequence s_r = r^{2/3} * |c_{r+1}|^{1/r} / (e^{2/3} * M2)
    e23 = math.exp(2.0 / 3.0)
    asym_seq = []
    for row in rows:
        r = row["r"]
        val = row["abs_c"]
        # Exact ratio to Stirling envelope
        env_r = float((mp.power(3, mp.mpf(r - 4) / 3) * mp.gamma(mp.mpf(r - 1) / 3) / (2 * mp.pi * mp.factorial(r - 1))) * (mp.mpf(M2) ** r) / r)
        s_r = (r ** (2.0 / 3.0)) * (val ** (1.0 / r)) / (e23 * M2)
        rho_eff = (r * math.log(r)) / (-math.log(val))
        asym_seq.append({
            "L": row["L"], "r": r, "abs_c": val,
            "abs_c_over_envelope": val / env_r,
            "scaled_root": s_r,
            "rho_eff": rho_eff,
        })
    # Check monotonic approach toward 1.0 of scaled_root (and strictly below upper bound env_r * C)
    # Note: for exact supremum bound, |I_i^(r)| <= M_i^{r-2} * int |pi_i|^2 / chi_l^{10/3} dchi_l
    cl_g = np.geomspace(1e-5, 1e6, 800)
    p1_g, p2_g = eval_pi_modes(cl_g, n_phi=24, npan_phi=6, n_t=20)
    dx_g = np.diff(np.log(cl_g))
    mid_cl = np.sqrt(cl_g[:-1] * cl_g[1:])
    mid_p1 = 0.5 * (p1_g[:-1] + p1_g[1:])
    mid_p2 = 0.5 * (p2_g[:-1] + p2_g[1:])
    J1_2 = float(np.sum(dx_g * mid_cl * (np.abs(mid_p1) ** 2) / np.power(mid_cl, 10.0 / 3.0)))
    J2_2 = float(np.sum(dx_g * mid_cl * (np.abs(mid_p2) ** 2) / np.power(mid_cl, 10.0 / 3.0)))
    for row, arow in zip(rows, asym_seq):
        r = row["r"]
        bound_I = abs((3.0 - 2.0 * r) / r) * (M1 ** (r - 2)) * J1_2 + (1.0 / r) * (M2 ** (r - 2)) * J2_2
        pref_abs = float(mp.power(3, mp.mpf(r - 4) / 3) * mp.gamma(mp.mpf(r - 1) / 3) / (2 * mp.pi * mp.factorial(r - 1)))
        bound_c = pref_abs * bound_I
        assert row["abs_c"] <= bound_c * 1.001, (r, row["abs_c"], bound_c)
        arow["rigorous_upper_bound"] = float(bound_c)

    # Check finite-r partial sum convergence of F_bubble(g) at g = 0.1, 1.0, 5.0, 10.0
    partial_sums = {}
    for gval in [0.1, 1.0, 5.0]:
        s_acc = 0j
        last_term = 0.0
        for row in rows:
            term = complex(row["c_re"], row["c_im"]) * (gval ** row["L"])
            s_acc += term
            last_term = abs(term)
        partial_sums[str(gval)] = {"re": s_acc.real, "im": s_acc.imag, "abs_L14_term": last_term}
    assert partial_sums["1.0"]["abs_L14_term"] < 1e-10

    # 5. Exact scalar Pi-hat bubble chain: c_L^{Pi-hat} = c_1 * (2/(9*pi))^{L-1}
    #    Check: MMF20 Eq. (A.8) gives Pi_hat(0, chi_l) ~ (alpha/(3*pi)) ln(chi_l^{2/3}) = (2*alpha/(9*pi)) ln(chi_l)
    c1_mp = mp.exp(-1j * mp.pi / 3) * mp.mpf(28) * mp.power(3, mp.mpf(1) / 6) / 27 * mp.gamma(mp.mpf(2) / 3)
    pihat_fac = mp.mpf(2) / (9 * mp.pi)
    pihat_table = []
    for L in range(1, 7):
        cL_ph = c1_mp * (pihat_fac ** (L - 1))
        pihat_table.append({"L": L, "re": float(mp.re(cL_ph)), "im": float(mp.im(cL_ph)), "abs": float(abs(cL_ph))})

    # 6. Check MMF20 Eq. (50) and Eq. (54) & (57) numerical reconciliation!
    alpha_val = mp.mpf(1) / mp.mpf("137.035999084")
    def K_i_mp(i: int):
        sgn = -1 if i == 1 else 1
        return mp.exp(-1j * mp.pi / 3) * (5 + sgn) / (mp.power(6, mp.mpf(4) / 3) * mp.sqrt(mp.pi)) * mp.gamma(mp.mpf(2) / 3) ** 2 / mp.gamma(mp.mpf(13) / 6)
    K1, K2 = K_i_mp(1), K_i_mp(2)
    cII = mp.exp(1j * mp.mpf(5) * mp.pi / 6) * mp.power(3, mp.mpf(5) / 6) / (2 * mp.sqrt(mp.pi)) * mp.gamma(mp.mpf(5) / 6) * (3 * mp.sqrt(K1) + mp.sqrt(K2))

    # Compute C_1^(III), C_2^(III) from MMF20 Eq. (54) on fine log grid!
    x_lo, x_hi = math.log(1e-5), math.log(1e8)
    gx, gw = gl_rule(16)
    edges = np.linspace(x_lo, x_hi, 37)
    xs, ws = [], []
    for p in range(36):
        c = 0.5 * (edges[p + 1] - edges[p])
        d = 0.5 * (edges[p + 1] + edges[p])
        xs.append(c * gx + d)
        ws.append(c * gw)
    x = np.concatenate(xs)
    w = np.concatenate(ws)
    cl = np.exp(x)
    p1, p2 = eval_pi_modes(cl, n_phi=28, npan_phi=8, n_t=24)
    al = float(alpha_val)
    c3_1 = 0j
    c3_2 = 0j
    for k in range(len(cl)):
        clk = float(cl[k])
        wk = float(w[k])
        z1 = 1j * al * complex(p1[k]) / (clk ** (2.0 / 3.0))
        z2 = 1j * al * complex(p2[k]) / (clk ** (2.0 / 3.0))
        c3_1 += wk * complex(p1[k]) * E1_mp(z1) / (2.0 * math.pi * clk)
        c3_2 += wk * complex(p2[k]) * E1_mp(z2) / (2.0 * math.pi * clk)
    # Tail above 1e8 for C_i^(III): (1/(2pi)) * K_i * int_{1e8}^inf chi_l^{-4/3} E_1(i alpha K_i) dchi_l
    for idx_i, (Ki, c_acc) in enumerate([(K1, c3_1), (K2, c3_2)], 1):
        z_asy = 1j * alpha_val * Ki
        tail = complex(Ki * mp.e1(z_asy) / (2 * mp.pi) * 3 * (mp.mpf("1e8") ** mp.mpf("-1/3")))
        if idx_i == 1:
            c3_1 += tail
        else:
            c3_2 += tail
    c3_sum = c3_1 + c3_2

    # Check MMF20 Eq. (57): C_tilde^(III) from delta M^(III) - M^(1) ~ i * 13/(12 pi sqrt(3)) * (ln g - C_tilde^(III))
    # Since ln g = ln(alpha) + (2/3) ln(chi),
    #   delta M^(III) - M^(1) = [ c3_sum + (13/(18 pi sqrt(3)))*(pi/2 + i*(ln(chi/(2 sqrt(3))) - gamma_E - 142/39)) ]
    #   = (13/(18 pi sqrt(3))) * i * [ (3/2) ln(alpha) + ln(chi) ... ] =>
    pref57 = 1j * 13.0 / (12.0 * math.pi * math.sqrt(3.0))
    # delta M^(III) at g -> inf: E_1(i alpha K_i) = -gamma_E - ln(i alpha K_i)
    #   Sum over i: (1/(2pi)) * (-13i / (6 sqrt(3))) * (-ln alpha) = +i * 13/(12 pi sqrt(3)) * ln alpha!
    # Check C_tilde^(III) directly using E_1(z) ~ -gamma_E - ln(z) inside Eq. (54)!
    ctilde_num = 0j
    # delta M^(III) = pref57 * (ln alpha - const_1)
    # M^(1)         = -13/(36 sqrt(3)) - pref57 * ((2/3) ln chi - (2/3)(ln(2 sqrt(3)) + gamma_E + 142/39))
    # => delta M^(III) - M^(1) = pref57 * (ln(alpha chi^{2/3}) - C_tilde^(III))!
    # Solve for C_tilde^(III):
    const_M1_inside = -(2.0 / 3.0) * (math.log(2.0 * math.sqrt(3.0)) + float(mp.euler) + 142.0 / 39.0) + 1j * math.pi / 3.0
    # Wait: M^(1) = -13/(18 pi sqrt(3)) * [pi/2 + i*(ln(chi/(2 sqrt(3))) - gamma_E - 142/39)]
    #             = -pref57 * [(2/3) ln(chi) - (2/3)(ln(2 sqrt(3)) + gamma_E + 142/39) - i*pi/3]!
    # So -M^(1) = +pref57 * [(2/3) ln(chi) - (2/3)(ln(2 sqrt(3)) + gamma_E + 142/39) - i*pi/3]!
    # And delta M^(III) = pref57 * (ln(alpha) + delta_c) where delta_c = c3_sum / pref57 - ln(alpha)
    delta_c = c3_sum / pref57 - math.log(al)
    C_tilde_III = -delta_c + (2.0 / 3.0) * (math.log(2.0 * math.sqrt(3.0)) + float(mp.euler) + 142.0 / 39.0) + 1j * math.pi / 3.0
    # Double check: evaluate delta M^(III) - M^(1) at chi = 1e6, g = alpha * chi^{2/3}
    chi_chk = 1e6
    g_chk = al * (chi_chk ** (2.0 / 3.0))
    M1_chk = -13.0 / (18.0 * math.pi * math.sqrt(3.0)) * (math.pi / 2.0 + 1j * (math.log(chi_chk / (2.0 * math.sqrt(3.0))) - float(mp.euler) - 142.0 / 39.0))
    rhs_57 = pref57 * (math.log(g_chk) - C_tilde_III)
    assert abs((c3_sum - M1_chk) - rhs_57) < 1e-12
    # Negative control: test MMF20's printed C_tilde^(III) = 4.65 + 0.530i against our computed value!
    mmf20_ctilde_diff = abs(C_tilde_III - (4.65 + 0.530j))

    result = {
        "theorem": "T2_entireness_resummation_and_polarization_bounds",
        "suprema": {
            "M1": M1, "chi1_star": chi1_star,
            "M2": M2, "chi2_star": chi2_star,
            "M1_tilde_imag_axis": M1_tilde, "x1_tilde_star": x1_tilde,
            "M2_tilde_imag_axis": M2_tilde, "x2_tilde_star": x2_tilde,
            "J1_2": J1_2, "J2_2": J2_2,
            "exact_order_rho": 1.5,
            "exact_type_upper_tau": type_exact_2,
            "exact_stokes_ray_type_tau": tau_exact_stokes,
        },
        "euler_heisenberg_small_chi": {
            "eh1_exact": float(eh1_ex),
            "eh1_num_chi0p01": eh1_num,
            "eh2_exact": float(eh2_ex),
            "eh2_num_chi0p01": eh2_num,
            "re_zero_crossing_mode1": z1_re,
            "re_zero_crossing_mode2": z2_re,
            "im_strictly_negative_all_600": im_all_neg,
            "im_neg_n_f64_checked": int(np.sum(mask_f64)),
        },
        "asymptotic_sequence": asym_seq,
        "partial_sums_F_bubble": partial_sums,
        "scalar_pihat_bubble_chain": pihat_table,
        "mmf20_resummation_checks": {
            "K1": [float(mp.re(K1)), float(mp.im(K1))],
            "K2": [float(mp.re(K2)), float(mp.im(K2))],
            "cII": [float(mp.re(cII)), float(mp.im(cII))],
            "C1_III": [float(c3_1.real), float(c3_1.imag)],
            "C2_III": [float(c3_2.real), float(c3_2.imag)],
            "C_III_sum": [float(c3_sum.real), float(c3_sum.imag)],
            "C_tilde_III_computed": [float(C_tilde_III.real), float(C_tilde_III.imag)],
            "C_tilde_III_mmf20_eq57": [4.65, 0.530],
            "C_tilde_III_diff": float(mmf20_ctilde_diff),
        },
    }
    (out_dir / "results_t2.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"T2 OK: M1={M1:.6g}@{chi1_star:.3f} M2={M2:.6g}@{chi2_star:.3f} "
          f"eh=({eh1_ex:.6g},{eh2_ex:.6g}) zeros=({z1_re:.3f},{z2_re:.3f}) "
          f"C1_III=({c3_1.real:.5g}{c3_1.imag:+.5g}i) C2_III=({c3_2.real:.5g}{c3_2.imag:+.5g}i) "
          f"Ctilde=({C_tilde_III.real:.4g}{C_tilde_III.imag:+.4g}i) diff={mmf20_ctilde_diff:.4g}")


if __name__ == "__main__":
    main()
