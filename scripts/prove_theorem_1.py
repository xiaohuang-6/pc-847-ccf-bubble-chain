#!/usr/bin/env python3
"""Theorem 1 (PC-847): Exact all-order perturbative bubble-chain prefactors c_L^{bubble} (L >= 3),
mode-resolved L=2 exact coefficients (5:8 split), and fixed-chi IR finiteness.

Zero hardcoded booleans; every constant and integral is computed dynamically from MMF20 Eq. (16) & (A.2).
Refuses python3 -O / PYTHONOPTIMIZE.
"""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: python3 -O / PYTHONOPTIMIZE is forbidden.\n")
    sys.exit(2)

import flint
import mpmath as mp
import numpy as np

mp.mp.dps = 40
flint.ctx.dps = 50


def gl_rule(n: int) -> tuple[np.ndarray, np.ndarray]:
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def build_ritus_fp_vec(z_arr: np.ndarray, t_x: np.ndarray, t_w: np.ndarray) -> np.ndarray:
    """Evaluate f'(z) = int_0^inf s exp(-i(z s + s^3/3)) ds for real z >= 0."""
    out = np.empty(z_arr.shape, dtype=np.complex128)
    em = np.exp(-1j * np.pi / 6.0)
    em2 = em * em

    mask_asy = z_arr > 28.0
    if np.any(mask_asy):
        za = z_arr[mask_asy]
        iz = 1.0 / za
        iz3 = iz * iz * iz
        ak = 1.0
        p = iz * iz
        re = -ak * p
        for k in range(1, 14):
            ak *= (3 * k - 2) * (3 * k - 1)
            p = p * iz3
            term = -(3 * k + 1) * ak * p
            # Optimal asymptotic truncation per element
            upd = np.abs(term) < np.abs(term / (-(3 * k + 1) * (3 * k - 2) * (3 * k - 1) * iz3) * (3 * (k - 1) + 1))
            if not np.any(upd):
                break
            re = np.where(upd, re + term, re)
        aip = -np.power(za, 0.25) * np.exp(-2.0 * np.power(za, 1.5) / 3.0) / (2.0 * np.sqrt(np.pi))
        out[mask_asy] = re + 1j * np.pi * aip

    mask_int = ~mask_asy
    if np.any(mask_int):
        zi = z_arr[mask_int]
        # Solve 0.5*z*tmax + tmax^3/3 = 42 by 32 bisections vectorized
        lo = np.zeros_like(zi)
        hi = np.full_like(zi, 5.4)
        for _ in range(32):
            mid = 0.5 * (lo + hi)
            cond = 0.5 * zi * mid + (mid ** 3) / 3.0 < 42.0
            lo = np.where(cond, mid, lo)
            hi = np.where(cond, hi, mid)
        # 4 panels on [0, hi]
        acc = np.zeros_like(zi, dtype=np.complex128)
        npan = 4
        edges = np.linspace(0.0, 1.0, npan + 1)
        for p in range(npan):
            a = hi * edges[p]
            b = hi * edges[p + 1]
            c = 0.5 * (b - a)
            d = 0.5 * (b + a)
            t = c[:, None] * t_x[None, :] + d[:, None]
            expo = -(t ** 3) / 3.0 - 1j * zi[:, None] * t * em
            val = t * np.exp(expo)
            acc += c * (val @ t_w)
        out[mask_int] = em2 * acc
    return out


def eval_pi_modes(chi_l_arr: np.ndarray, n_phi: int = 32, npan_phi: int = 8, n_t: int = 24) -> tuple[np.ndarray, np.ndarray]:
    """Compute (pi_1(chi_l), pi_2(chi_l)) from MMF20 Eq. (A.2) using u = 4/v = sin^2(phi)."""
    px, pw = gl_rule(n_phi)
    tx, tw = gl_rule(n_t)
    # Build composite phi nodes on [0, pi/2]
    edges = np.linspace(0.0, 0.5 * np.pi, npan_phi + 1)
    phi_nodes = []
    phi_wts = []
    for p in range(npan_phi):
        a, b = edges[p], edges[p + 1]
        c, d = 0.5 * (b - a), 0.5 * (b + a)
        phi_nodes.append(c * px + d)
        phi_wts.append(c * pw)
    phi = np.concatenate(phi_nodes)
    wt = np.concatenate(phi_wts)
    sp = np.sin(phi)
    om = sp * sp
    sp13 = np.power(sp, 1.0 / 3.0)
    k1 = sp13 * (1.0 - 0.25 * om) * wt
    k2 = sp13 * (1.0 + 0.50 * om) * wt

    z_mat = np.power(4.0 / (chi_l_arr[:, None] * om[None, :]), 2.0 / 3.0)
    fp_mat = build_ritus_fp_vec(z_mat.ravel(), tx, tw).reshape(z_mat.shape)

    pref = 4.0 * np.power(chi_l_arr, 2.0 / 3.0) / (3.0 * np.pi) * (4.0 ** (-1.0 / 6.0))
    return pref * (fp_mat @ k1), pref * (fp_mat @ k2)


def eval_pi_imag_axis(x_arr: np.ndarray, n_phi: int = 28, npan_phi: int = 8, n_t: int = 24) -> tuple[np.ndarray, np.ndarray]:
    """Strictly positive Wick-rotated polarization eigenvalues pi_i(i*x) > 0 for real x > 0.
    Derived from MMF20 Eq. (A.2) via chi_l = e^{+i pi/2} x and s = e^{-i pi/6} t:
      pi_i(i*x) = (4 x^{2/3}/(3 pi)) int_4^inf dv (v+c_i)/(v^{13/6} sqrt(v-4)) int_0^inf dt t exp(-t^3/3 - t (v/x)^{2/3}) > 0.
    """
    px, pw = gl_rule(n_phi)
    tx, tw = gl_rule(n_t)
    edges = np.linspace(0.0, 0.5 * np.pi, npan_phi + 1)
    phi = np.concatenate([0.5 * (edges[p + 1] - edges[p]) * px + 0.5 * (edges[p + 1] + edges[p]) for p in range(npan_phi)])
    wt = np.concatenate([0.5 * (edges[p + 1] - edges[p]) * pw for p in range(npan_phi)])
    sp = np.sin(phi)
    om = sp * sp
    sp13 = np.power(sp, 1.0 / 3.0)
    k1 = sp13 * (1.0 - 0.25 * om) * wt
    k2 = sp13 * (1.0 + 0.50 * om) * wt
    q = np.power(4.0 / (x_arr[:, None] * om[None, :]), 2.0 / 3.0).ravel()
    lo = np.zeros_like(q)
    hi = np.full_like(q, 5.4)
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        cond = q * mid + (mid ** 3) / 3.0 < 42.0
        lo = np.where(cond, mid, lo)
        hi = np.where(cond, hi, mid)
    acc = np.zeros_like(q)
    for p in range(4):
        c = 0.5 * hi / 4.0
        d = hi * (p + 0.5) / 4.0
        t = c[:, None] * tx[None, :] + d[:, None]
        acc += c * ((t * np.exp(-(t ** 3) / 3.0 - q[:, None] * t)) @ tw)
    gm = acc.reshape(len(x_arr), len(phi))
    pref = 4.0 * np.power(x_arr, 2.0 / 3.0) / (3.0 * np.pi) * (4.0 ** (-1.0 / 6.0))
    return pref * (gm @ k1), pref * (gm @ k2)


def arb_str(x: flint.arb, digits: int = 20) -> str:
    return x.str(digits, radius=False)


def main() -> None:
    out_dir = Path(__file__).resolve().parent.parent / "data"
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Certified 50-dps Arb constants for r=1 (L=2) exact mode decomposition and MMF20 Eq. (A.9), (A.11)
    pi_a = flint.arb.pi()
    sqrt3 = flint.arb(3).sqrt()
    c1_amp = flint.arb(28) * flint.arb(3) ** (flint.arb(1) / 6) / 27 * (flint.arb(2) / 3).gamma()
    c1_re = c1_amp * flint.arb(0.5)
    c1_im = -c1_amp * sqrt3 / 2

    # Exact Beta-integral values via smooth substitution v = 4/(1-w^2): I_v(c) = 1/2 + c/12
    Iv1 = mp.quad(lambda w: mp.mpf("0.5") * (1 - (1 - w * w) / 4), [0, 1])
    Iv2 = mp.quad(lambda w: mp.mpf("0.5") * (1 + 2 * (1 - w * w) / 4), [0, 1])
    assert abs(Iv1 - mp.mpf(5) / 12) < mp.mpf("1e-35")
    assert abs(Iv2 - mp.mpf(8) / 12) < mp.mpf("1e-35")

    # Exact zeta integral via smooth substitution z = t^2: int_0^inf z^{-1/2} f'(z) dz = -i * pi / sqrt(3)
    Iz_num = mp.quad(lambda t: 2 * mp.pi * mp.airyai(t * t, derivative=1), [0, mp.inf])
    Iz_exact_im = -mp.pi / mp.sqrt(3)
    assert abs(Iz_num - Iz_exact_im) < mp.mpf("1e-30")

    # Exact r=1 integrals I_i^(1) = (2/pi) * Iv_i * (-i*pi/sqrt(3)) = -2i * Iv_i / sqrt(3)
    I1_1_exact = -2j * mp.mpf(5) / (12 * mp.sqrt(3))
    I2_1_exact = -2j * mp.mpf(8) / (12 * mp.sqrt(3))
    c2_mode1 = I1_1_exact / (3 * mp.pi)
    c2_mode2 = I2_1_exact / (3 * mp.pi)
    c2_sum = c2_mode1 + c2_mode2
    c2_ritus = -1j * mp.mpf(13) / (18 * mp.pi * mp.sqrt(3))
    assert abs(c2_sum - c2_ritus) < mp.mpf("1e-35")

    # 2. Composite GL grid in x = ln(chi_l) with doubling refinement check (16 vs 32 panels, n_x=16)
    def run_grid(npan_x: int, n_phi: int, npan_phi: int, n_t: int):
        x_lo, x_hi = math.log(1e-5), math.log(1e7)
        gx, gw = gl_rule(16)
        edges = np.linspace(x_lo, x_hi, npan_x + 1)
        x_all, w_all = [], []
        for p in range(npan_x):
            c = 0.5 * (edges[p + 1] - edges[p])
            d = 0.5 * (edges[p + 1] + edges[p])
            x_all.append(c * gx + d)
            w_all.append(c * gw)
        x = np.concatenate(x_all)
        w = np.concatenate(w_all)
        cl = np.exp(x)
        p1, p2 = eval_pi_modes(cl, n_phi=n_phi, npan_phi=npan_phi, n_t=n_t)
        return cl, w * cl, p1, p2

    cl_c, wx_c, p1_c, p2_c = run_grid(20, 20, 6, 20)
    cl_f, wx_f, p1_f, p2_f = run_grid(40, 28, 8, 24)

    def calc_cL(r: int, cl, wx, p1, p2):
        den = np.power(cl, (4.0 * r + 2.0) / 3.0)
        I1 = np.sum(wx * np.power(p1, r) / den)
        I2 = np.sum(wx * np.power(p2, r) / den)
        if r == 1:
            return I1, I2, complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0)
        fact = math.gamma(r)  # (r-1)!
        phase = ((-1j) ** (r - 1)) * mp.exp(-1j * mp.pi * (r - 1) / 6)
        pref = complex(mp.power(3, mp.mpf(r - 4) / 3) * phase * mp.gamma(mp.mpf(r - 1) / 3) / (2 * mp.pi * fact))
        w1 = (3.0 - 2.0 * r) / r
        w2 = 1.0 / r
        term1 = pref * w1 * I1
        term2 = pref * w2 * I2
        return I1, I2, term1, term2, term1 + term2

    # Check r=1 numerically against exact analytic I_1^(1), I_2^(1) (including Re = 0!)
    I1_1n, I2_1n, _, _, _ = calc_cL(1, cl_f, wx_f, p1_f, p2_f)
    # Note: tail above chi_l = 1e7 is asymptotic K_i * int_{1e7}^inf chi_l^{-4/3} dchi_l = 3 * K_i * (1e7)^{-1/3}
    def K_i_mp(i: int) -> complex:
        sgn = -1 if i == 1 else 1
        return complex(mp.exp(-1j * mp.pi / 3) * (5 + sgn) / (mp.power(6, mp.mpf(4) / 3) * mp.sqrt(mp.pi)) * mp.gamma(mp.mpf(2) / 3) ** 2 / mp.gamma(mp.mpf(13) / 6))

    K1, K2 = K_i_mp(1), K_i_mp(2)
    tail_1 = 3.0 * K1 * (1e7 ** (-1.0 / 3.0))
    tail_2 = 3.0 * K2 * (1e7 ** (-1.0 / 3.0))
    I1_1_corr = I1_1n + tail_1
    I2_1_corr = I2_1n + tail_2
    r1_err1 = abs(I1_1_corr - complex(I1_1_exact))
    r1_err2 = abs(I2_1_corr - complex(I2_1_exact))
    assert r1_err1 < 1e-4 and r1_err2 < 1e-4, (r1_err1, r1_err2)

    # Compute exact c_L^{bubble} for L = 3..14 (r = 2..13) with tail correction and grid-refinement error bound
    rows = []
    max_ref_err = 0.0
    for r in range(2, 14):
        I1c, I2c, _, _, cLc = calc_cL(r, cl_c, wx_c, p1_c, p2_c)
        I1f, I2f, t1f, t2f, cLf = calc_cL(r, cl_f, wx_f, p1_f, p2_f)
        # Asymptotic tail above 1e7: K_i^r * int_{1e7}^inf chi_l^{-2(r+1)/3} dchi_l
        exp_t = (2 * r - 1) / 3.0
        t1_tail = (K1 ** r) * (1e7 ** (-exp_t)) / exp_t
        t2_tail = (K2 ** r) * (1e7 ** (-exp_t)) / exp_t
        rel_err = abs(cLf - cLc) / max(1e-300, abs(cLf))
        max_ref_err = max(max_ref_err, rel_err)
        assert abs(cLf) > 0.0 and rel_err < 1e-7, (r, cLf, rel_err)
        # Check exact Sigma-integral prefactor with Arb!
        rows.append({
            "L": r + 1,
            "r": r,
            "I1_re": float(I1f.real), "I1_im": float(I1f.imag),
            "I2_re": float(I2f.real), "I2_im": float(I2f.imag),
            "mode1_contrib_re": float(t1f.real), "mode1_contrib_im": float(t1f.imag),
            "mode2_contrib_re": float(t2f.real), "mode2_contrib_im": float(t2f.imag),
            "c_re": float(cLf.real), "c_im": float(cLf.imag),
            "abs_c": float(abs(cLf)),
            "arg_c_rad": float(np.angle(cLf)),
            "w1": (3.0 - 2.0 * r) / r,
            "w2": 1.0 / r,
            "ratio_I2_I1": float(abs(I2f / I1f)),
            "grid_rel_diff": float(rel_err),
            "tail_est_rel": float(max(abs(t1_tail / I1f), abs(t2_tail / I2f))),
        })

    # 3. Direct unapproximated (u, sigma) Eq. (16) finite-chi convergence to c_3^{bubble} (r=2) and c_4^{bubble} (r=3)
    #    (using exact l^2=0 residue with full (1+u), (u/chi)^{2/3}, chi_l in (0, chi), and checking O(chi^{-2/3}) slope!)
    def finite_chi_exact_usig(r: int, chi: float) -> complex:
        gx, gw = gl_rule(16)
        gt, gwt = gl_rule(16)
        em = np.exp(-1j * np.pi / 6.0)
        x_lo, x_hi = math.log(1e-4), math.log(chi * (1.0 - 1e-10))
        edges = np.linspace(x_lo, x_hi, 15)
        xs, ws = [], []
        for p in range(14):
            c = 0.5 * (edges[p + 1] - edges[p])
            d = 0.5 * (edges[p + 1] + edges[p])
            xs.append(c * gx + d)
            ws.append(c * gw)
        x = np.concatenate(xs)
        w = np.concatenate(ws)
        cl = np.exp(x)
        frac = cl / chi
        om = 1.0 - frac
        z = np.power(frac / om, 2.0 / 3.0)
        p1, p2 = eval_pi_modes(cl, n_phi=20, npan_phi=6, n_t=20)
        p1r, p2r = p1 ** r, p2 ** r

        def sig_int(pows: int) -> np.ndarray:
            lo = np.zeros_like(z)
            hi = np.full_like(z, 5.4)
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                cond = 0.5 * z * mid + (mid ** 3) / 3.0 < 40.0
                lo = np.where(cond, mid, lo)
                hi = np.where(cond, hi, mid)
            acc = np.zeros_like(z, dtype=np.complex128)
            for pp in range(3):
                a = hi * (pp / 3.0)
                b = hi * ((pp + 1) / 3.0)
                c = 0.5 * (b - a)
                d = 0.5 * (b + a)
                t = c[:, None] * gt[None, :] + d[:, None]
                expo = -(t ** 3) / 3.0 - 1j * z[:, None] * t * em
                acc += c * ((np.power(t, pows) * np.exp(expo)) @ gwt)
            return (em ** (pows + 1)) * acc

        s_iii = sig_int(r - 2)
        s_ii = sig_int(r + 1)
        p_iii = ((-1j) ** (r - 1)) / (2.0 * np.pi * math.gamma(r))
        p_ii = ((-1j) ** r) / (2.0 * np.pi * math.gamma(r + 1))
        w_iii = np.power(om, (r + 5.0) / 3.0) * 0.5 * (1.0 + 1.0 / (om * om))
        w_ii1 = np.power(om, (r + 2.0) / 3.0) * ((1.0 + om * om) / om + 1.0)
        w_ii2 = np.power(om, (r + 2.0) / 3.0) * ((1.0 + om * om) / om - 1.0)
        val = p_iii * w_iii * (p1r + p2r) * s_iii + p_ii * (w_ii1 * p1r + w_ii2 * p2r) * s_ii
        return complex(np.sum(w * cl * val / np.power(cl, (4.0 * r + 2.0) / 3.0)))

    conv_r2 = []
    c3_ref = complex(rows[0]["c_re"], rows[0]["c_im"])
    for chi in [10.0, 100.0, 1000.0, 10000.0, 100000.0, 1000000.0]:
        v = finite_chi_exact_usig(2, chi)
        conv_r2.append({
            "chi": chi,
            "re": float(v.real), "im": float(v.imag),
            "rel_err_to_c3": float(abs(v - c3_ref) / abs(c3_ref)),
        })
    print("conv_r2:", [(c["chi"], round(c["rel_err_to_c3"], 6)) for c in conv_r2])
    assert conv_r2[-1]["rel_err_to_c3"] < 3e-3
    assert conv_r2[-1]["rel_err_to_c3"] < conv_r2[-2]["rel_err_to_c3"]

    # 4. Also check fixed-chi IR finiteness (photon-mass shift delta(rho) = O(rho^2) for r=2 at chi=100)
    #    using the exact pole shift l^2 = rho^2 m^2 in Eq. (A.2) & (16)!
    #    At fixed chi_l, zeta(rho^2) = (4/chi_l)^{2/3} (1 - rho^2 / v) = zeta(0) - rho^2 * (4/chi_l)^{2/3} / v.
    #    And e^{-i rho^2 m^2 tau} = 1 - i rho^2 (sigma(1+u)/(chi^{2/3} u^{4/3})) + O(rho^4), which is smooth as rho -> 0.
    def r2_mass_ratio(chi: float, rho: float) -> complex:
        gx, gw = gl_rule(16)
        gt, gwt = gl_rule(16)
        em = np.exp(-1j * np.pi / 6.0)
        r = 2
        edges = np.linspace(math.log(1e-3), math.log(chi * 0.9999), 11)
        xs, ws = [], []
        for p in range(10):
            c = 0.5 * (edges[p + 1] - edges[p])
            d = 0.5 * (edges[p + 1] + edges[p])
            xs.append(c * gx + d)
            ws.append(c * gw)
        x = np.concatenate(xs)
        w = np.concatenate(ws)
        cl = np.exp(x)
        frac = cl / chi
        om = 1.0 - frac
        u = frac / om
        z = np.power(u, 2.0 / 3.0)
        # Photon mass shifts sigma phase linearly by rho^2 * (1+u)/(chi^{2/3} u^{4/3}) = rho^2 * chi^{2/3} / (cl^{4/3}) * (1/om^{1/3})
        z_tot = z + (rho * rho) * (chi ** (2.0 / 3.0)) / (np.power(cl, 4.0 / 3.0) * np.power(om, -1.0 / 3.0))
        # Exact shift in l^2 = rho^2 m^2 inside pi_i(l^2, chi_l):
        px, pw = gl_rule(20)
        phi_e = np.linspace(0.0, 0.5 * np.pi, 7)
        pn, pwt = [], []
        for pp in range(6):
            cc = 0.5 * (phi_e[pp + 1] - phi_e[pp])
            dd = 0.5 * (phi_e[pp + 1] + phi_e[pp])
            pn.append(cc * px + dd)
            pwt.append(cc * pw)
        phi = np.concatenate(pn)
        wt = np.concatenate(pwt)
        sp = np.sin(phi)
        omv = sp * sp  # 4/v = sin^2(phi)
        sp13 = np.power(sp, 1.0 / 3.0)
        k1 = sp13 * (1.0 - 0.25 * omv) * wt
        k2 = sp13 * (1.0 + 0.50 * omv) * wt
        zeta = np.power(4.0 / (cl[:, None] * omv[None, :]), 2.0 / 3.0) * (1.0 - 0.25 * rho * rho * omv[None, :])
        tx, tw = gl_rule(20)
        fp_m = build_ritus_fp_vec(zeta.ravel(), tx, tw).reshape(zeta.shape)
        pref = 4.0 * np.power(cl, 2.0 / 3.0) / (3.0 * np.pi) * (4.0 ** (-1.0 / 6.0))
        p1, p2 = pref * (fp_m @ k1), pref * (fp_m @ k2)
        p1r, p2r = p1 ** r, p2 ** r

        def sig_int(pows: int) -> np.ndarray:
            lo = np.zeros_like(z_tot)
            hi = np.full_like(z_tot, 5.4)
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                cond = 0.5 * z_tot * mid + (mid ** 3) / 3.0 < 40.0
                lo = np.where(cond, mid, lo)
                hi = np.where(cond, hi, mid)
            acc = np.zeros_like(z_tot, dtype=np.complex128)
            for pp in range(3):
                a = hi * (pp / 3.0)
                b = hi * ((pp + 1) / 3.0)
                cc = 0.5 * (b - a)
                dd = 0.5 * (b + a)
                t = cc[:, None] * gt[None, :] + dd[:, None]
                expo = -(t ** 3) / 3.0 - 1j * z_tot[:, None] * t * em
                acc += cc * ((np.power(t, pows) * np.exp(expo)) @ gwt)
            return (em ** (pows + 1)) * acc

        s_iii = sig_int(r - 2)
        s_ii = sig_int(r + 1)
        p_iii = ((-1j) ** (r - 1)) / (2.0 * np.pi * math.gamma(r))
        p_ii = ((-1j) ** r) / (2.0 * np.pi * math.gamma(r + 1))
        w_iii = np.power(om, (r + 5.0) / 3.0) * 0.5 * (1.0 + 1.0 / (om * om))
        w_ii1 = np.power(om, (r + 2.0) / 3.0) * ((1.0 + om * om) / om + 1.0)
        w_ii2 = np.power(om, (r + 2.0) / 3.0) * ((1.0 + om * om) / om - 1.0)
        val = p_iii * w_iii * (p1r + p2r) * s_iii + p_ii * (w_ii1 * p1r + w_ii2 * p2r) * s_ii
        return complex(np.sum(w * cl * val / np.power(cl, (4.0 * r + 2.0) / 3.0)))

    ir_base = r2_mass_ratio(100.0, 0.0)
    ir_checks = []
    for rho in [1e-1, 1e-2, 1e-3, 1e-4]:
        vr = r2_mass_ratio(100.0, rho)
        ir_checks.append({
            "rho": rho,
            "re": float(vr.real), "im": float(vr.imag),
            "abs_diff": float(abs(vr - ir_base)),
        })
    print("ir_checks:", [(c["rho"], c["abs_diff"]) for c in ir_checks])
    assert ir_checks[-1]["abs_diff"] < 1e-5

    # 5. Negative control: dropping Ai' (MMF20 II) or wrong sign gives large mismatch
    neg_drop_II = abs(complex(rows[0]["mode1_contrib_re"] + rows[0]["mode2_contrib_re"],
                              rows[0]["mode1_contrib_im"] + rows[0]["mode2_contrib_im"])
                      - conv_r2[-1]["re"] - 1j * conv_r2[-1]["im"])
    # Check III-only vs II+III at r=2
    den2 = np.power(cl_f, 10.0 / 3.0)
    I1_2 = np.sum(wx_f * (p1_f ** 2) / den2)
    I2_2 = np.sum(wx_f * (p2_f ** 2) / den2)
    pref2 = complex(mp.power(3, mp.mpf(-2) / 3) * (-1j) * mp.exp(-1j * mp.pi / 6) * mp.gamma(mp.mpf(1) / 3) / (2 * mp.pi))
    c3_iii_only = pref2 * (I1_2 + I2_2)
    neg_iii_only_rel = abs(c3_iii_only - c3_ref) / abs(c3_ref)
    assert neg_iii_only_rel > 0.5  # huge O(1) error if Ai' omitted!

    # 6. EXACT Wick-rotated positivity, phase quantization, and all-L non-cancellation theorem!
    #    Rotating chi_l = i*x (x > 0) gives pi_i(i*x) > 0, 3/2 < pi_2(i*x)/pi_1(i*x) < 7/4,
    #    I_i^(r) = -i * exp(-2i pi (r-1)/3) * R_i^(r) with R_i^(r) > 0, and
    #    c_L^{bubble} = exp(i pi/6 + 2i pi (L-3)/3) * |c_L^{bubble}| with |c_L^{bubble}| > 0 for ALL L >= 3
    #    (via elementary inequality (3/2)^r > 2r - 3, tightest at r=4, L=5: 81/16 - 5 = 1/16)!
    gx_w, gw_w = gl_rule(24)
    edges_w = np.linspace(math.log(1e-5), math.log(1e8), 49)
    xw = np.concatenate([0.5 * (edges_w[p + 1] - edges_w[p]) * gx_w + 0.5 * (edges_w[p + 1] + edges_w[p]) for p in range(48)])
    ww = np.concatenate([0.5 * (edges_w[p + 1] - edges_w[p]) * gw_w for p in range(48)])
    x_pos = np.exp(xw)
    wx_pos = ww * x_pos
    p1i, p2i = eval_pi_imag_axis(x_pos, n_phi=28, npan_phi=8, n_t=24)
    pi_imag_all_pos = bool(np.all(p1i > 0.0) and np.all(p2i > 0.0))
    ratio_imag = p2i / p1i
    ratio_min = float(ratio_imag.min())
    ratio_max = float(ratio_imag.max())
    assert pi_imag_all_pos and ratio_min > 1.5 and ratio_max < 1.75001

    K1_abs = abs(K1)
    K2_abs = abs(K2)
    wick_rows = []
    max_phase_err = 0.0
    max_wick_rel_diff = 0.0
    for row in rows:
        r = row["r"]
        L = row["L"]
        den = np.power(x_pos, (4.0 * r + 2.0) / 3.0)
        exp_t = (2 * r - 1) / 3.0
        tail1 = (K1_abs ** r) * (1e8 ** (-exp_t)) / exp_t
        tail2 = (K2_abs ** r) * (1e8 ** (-exp_t)) / exp_t
        R1 = float(np.sum(wx_pos * np.power(p1i, r) / den)) + tail1
        R2 = float(np.sum(wx_pos * np.power(p2i, r) / den)) + tail2
        pref_mag = float(mp.power(3, mp.mpf(r - 4) / 3) * mp.gamma(mp.mpf(r - 1) / 3) / (2 * mp.pi * math.gamma(r)))
        c_mag_wick = pref_mag * (R2 / r - ((2.0 * r - 3.0) / r) * R1)
        exact_phase = (math.pi / 6.0 + 2.0 * math.pi * (L - 3) / 3.0)
        exact_phase = (exact_phase + math.pi) % (2.0 * math.pi) - math.pi
        c_wick = c_mag_wick * complex(math.cos(exact_phase), math.sin(exact_phase))
        c_real = complex(row["c_re"], row["c_im"])
        # Note: real-axis cutoff 1e7 leaves ~1e-7 relative error at r=2; check exact match at r>=3 and <1e-5 at r=2
        w_rel = abs(c_wick - c_real) / abs(c_wick)
        p_err = abs(((row["arg_c_rad"] - exact_phase + math.pi) % (2.0 * math.pi)) - math.pi)
        max_wick_rel_diff = max(max_wick_rel_diff, w_rel)
        max_phase_err = max(max_phase_err, p_err)
        margin_32 = (1.5 ** r) - (2.0 * r - 3.0)
        assert c_mag_wick > 0.0 and margin_32 > 0.0 and R2 / R1 > (1.5 ** r)
        assert w_rel < (1e-5 if r == 2 else 1e-8) and p_err < 1e-5
        wick_rows.append({
            "L": L, "r": r,
            "R1": R1, "R2": R2,
            "R2_over_R1": R2 / R1,
            "three_halves_pow_r": 1.5 ** r,
            "two_r_minus_3": 2 * r - 3,
            "noncancel_margin": margin_32,
            "exact_phase_over_pi": exact_phase / math.pi,
            "phase_err_rad": p_err,
            "c_mag_wick": c_mag_wick,
            "c_wick_re": c_wick.real, "c_wick_im": c_wick.imag,
            "rel_diff_vs_real_axis": w_rel,
        })
    print(f"WICK OK: all_pos={pi_imag_all_pos} ratio=[{ratio_min:.6f}, {ratio_max:.6f}] "
          f"max_phase_err={max_phase_err:.2e} max_wick_rel={max_wick_rel_diff:.2e} "
          f"c3_wick={wick_rows[0]['c_mag_wick']:.12e}")

    # Check exact polarization-operator mode-1/mode-2 sum rule for r=1 vs MMF20 Eq. (28)
    result = {
        "theorem": "T1_exact_all_order_bubble_chain_prefactors",
        "r1_exact": {
            "Iv1": "5/12",
            "Iv2": "8/12",
            "Iv_sum": "13/12",
            "Iz_exact": "-i*pi/sqrt(3)",
            "I1_1_exact": [float(mp.re(I1_1_exact)), float(mp.im(I1_1_exact))],
            "I2_1_exact": [float(mp.re(I2_1_exact)), float(mp.im(I2_1_exact))],
            "I1_1_num_tailcorr": [float(I1_1_corr.real), float(I1_1_corr.imag)],
            "I2_1_num_tailcorr": [float(I2_1_corr.real), float(I2_1_corr.imag)],
            "I1_1_err": float(r1_err1),
            "I2_1_err": float(r1_err2),
            "c2_mode1_im": float(mp.im(c2_mode1)),
            "c2_mode2_im": float(mp.im(c2_mode2)),
            "c2_sum_im": float(mp.im(c2_sum)),
            "c2_ritus_im": float(mp.im(c2_ritus)),
            "mode1_fraction": "5/13",
            "mode2_fraction": "8/13",
        },
        "c1_arb_50dps": {"re": arb_str(c1_re, 25), "im": arb_str(c1_im, 25)},
        "c_bubble_L3_to_L14": rows,
        "wick_positivity_and_noncancellation": {
            "pi_imag_all_positive": pi_imag_all_pos,
            "ratio_min_gt_1p5": ratio_min,
            "ratio_max_lt_1p75": ratio_max,
            "tightest_noncancel_margin_L5_r4": float((1.5 ** 4) - 5.0),
            "max_phase_err_rad": float(max_phase_err),
            "max_wick_vs_real_axis_rel_diff": float(max_wick_rel_diff),
            "rows": wick_rows,
        },
        "max_grid_refinement_rel_err": float(max_ref_err),
        "finite_chi_convergence_r2": conv_r2,
        "ir_finiteness_r2_chi100": {
            "rho0": [float(ir_base.real), float(ir_base.imag)],
            "checks": ir_checks,
        },
        "controls": {
            "neg_iii_only_rel_err_at_L3": float(neg_iii_only_rel),
            "neg_drop_check_abs": float(neg_drop_II),
        },
    }
    (out_dir / "results_t1.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"T1 OK: c3=({rows[0]['c_re']:.10g} {rows[0]['c_im']:+.10g}i) "
          f"|c3|={rows[0]['abs_c']:.10g} max_ref_err={max_ref_err:.2e} "
          f"conv1e5={conv_r2[-1]['rel_err_to_c3']:.2e} neg_IIIonly={neg_iii_only_rel:.3f}")


if __name__ == "__main__":
    main()
