#!/usr/bin/env python3
"""Publication-quality PNG figures for PC-847 (deterministic bytes across double-runs)."""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: python3 -O / PYTHONOPTIMIZE is forbidden.\n")
    sys.exit(2)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from prove_theorem_1 import eval_pi_modes

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "savefig.dpi": 150,
    "savefig.facecolor": "white",
})


def save_det(fig: plt.Figure, path: Path) -> None:
    fig.savefig(path, format="png", metadata={"Software": None})
    plt.close(fig)


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    data = root / "data"
    figs = root / "figures"
    figs.mkdir(parents=True, exist_ok=True)

    t1 = json.loads((data / "results_t1.json").read_text())
    t2 = json.loads((data / "results_t2.json").read_text())
    t3 = json.loads((data / "results_t3.json").read_text())

    # Fig 1: Polarization eigenvalues pi_{1,2}(chi_l) and |pi_i|/chi_l^{4/3} peak
    cl = np.geomspace(1e-2, 1e4, 260)
    p1, p2 = eval_pi_modes(cl, n_phi=24, npan_phi=6, n_t=20)
    # Mask float64 underflow floor of |Im pi_i| below chi_l = 0.12 (physically exp(-8/(3 chi_l)) << 1e-10)
    im1 = np.where(cl >= 0.12, np.abs(p1.imag), np.nan)
    im2 = np.where(cl >= 0.12, np.abs(p2.imag), np.nan)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    ax1.loglog(cl, np.abs(p1.real), label=r"$|\mathrm{Re}\,\pi_1(\chi_l)|$", lw=1.6)
    ax1.loglog(cl, im1, label=r"$|\mathrm{Im}\,\pi_1(\chi_l)|$", lw=1.6, ls="--")
    ax1.loglog(cl, np.abs(p2.real), label=r"$|\mathrm{Re}\,\pi_2(\chi_l)|$", lw=1.6)
    ax1.loglog(cl, im2, label=r"$|\mathrm{Im}\,\pi_2(\chi_l)|$", lw=1.6, ls="--")
    ax1.axvline(t2["euler_heisenberg_small_chi"]["re_zero_crossing_mode1"], color="C0", ls=":", alpha=0.6)
    ax1.axvline(t2["euler_heisenberg_small_chi"]["re_zero_crossing_mode2"], color="C2", ls=":", alpha=0.6)
    ax1.set_ylim(1e-10, 2e2)
    ax1.set_xlabel(r"$\chi_l$")
    ax1.set_ylabel(r"$|\pi_i(\chi_l)| = |\Pi_i(0,\chi_l)|/(\alpha m^2)$")
    ax1.set_title(r"1-loop CCF polarization eigenvalues (zero-crossings dotted)")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="lower right")

    den = np.power(cl, 4.0 / 3.0)
    ax2.semilogx(cl, np.abs(p1) / den, label=r"$|\pi_1(\chi_l)|/\chi_l^{4/3}$", lw=1.8)
    ax2.semilogx(cl, np.abs(p2) / den, label=r"$|\pi_2(\chi_l)|/\chi_l^{4/3}$", lw=1.8)
    m1, x1 = t2["suprema"]["M1"], t2["suprema"]["chi1_star"]
    m2, x2 = t2["suprema"]["M2"], t2["suprema"]["chi2_star"]
    ax2.scatter([x1, x2], [m1, m2], color=["C0", "C1"], zorder=5, s=40)
    ax2.annotate(rf"$M_1={m1:.4f}$ ($\chi_l^*={x1:.2f}$)", (x1, m1), xytext=(x1 * 2.2, m1 * 0.90),
                 arrowprops=dict(arrowstyle="-", color="C0", lw=0.7), fontsize=8)
    ax2.annotate(rf"$M_2={m2:.4f}$ ($\chi_l^*={x2:.2f}$)", (x2, m2), xytext=(x2 * 2.2, m2 * 0.96),
                 arrowprops=dict(arrowstyle="-", color="C1", lw=0.7), fontsize=8)
    ax2.set_xlabel(r"$\chi_l$")
    ax2.set_ylabel(r"$|\pi_i(\chi_l)| / \chi_l^{4/3}$")
    ax2.set_title(r"Uniform supremum governing order-$\rho=3/2$ entireness")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend()
    fig.tight_layout()
    save_det(fig, figs / "fig1_polarization_and_suprema.png")

    # Fig 2: Exact |c_L^{bubble}| super-exponential decay + upper bound + mode 1/2 weights
    rows = t1["c_bubble_L3_to_L14"]
    arows = t2["asymptotic_sequence"]
    Ls = [r["L"] for r in rows]
    abs_c = [r["abs_c"] for r in rows]
    ub = [a["rigorous_upper_bound"] for a in arows]
    m1c = [math.hypot(r["mode1_contrib_re"], r["mode1_contrib_im"]) for r in rows]
    m2c = [math.hypot(r["mode2_contrib_re"], r["mode2_contrib_im"]) for r in rows]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    ax1.semilogy(Ls, abs_c, "o-", lw=1.8, ms=5, label=r"$|c_L^{\mathrm{bubble}}|$ (exact)")
    ax1.semilogy(Ls, ub, "s--", lw=1.4, ms=4, label=r"Rigorous supremum bound")
    ax1.semilogy(Ls, m1c, "^:", lw=1.2, ms=4, label=r"Mode 1 $|c_L^{(1)}|$")
    ax1.semilogy(Ls, m2c, "v:", lw=1.2, ms=4, label=r"Mode 2 $|c_L^{(2)}|$")
    ax1.set_xlabel(r"Loop order $L = r + 1$")
    ax1.set_ylabel("Magnitude")
    ax1.set_title(r"Exact bubble-chain prefactors $c_L^{\mathrm{bubble}}$ ($L=3\dots 14$)")
    ax1.set_xticks(Ls)
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend()

    conv = t1["finite_chi_convergence_r2"]
    chis = [c["chi"] for c in conv]
    errs = [c["rel_err_to_c3"] for c in conv]
    ref_line = errs[1] * np.power(np.array(chis) / chis[1], -2.0 / 3.0)
    ax2.loglog(chis, errs, "o-", lw=1.8, ms=6, label=r"$|f_3^{\mathrm{bub}}(\chi)/\chi^{5/3} - c_3^{\mathrm{bubble}}| / |c_3^{\mathrm{bubble}}|$")
    ax2.loglog(chis, ref_line, "--", lw=1.4, label=r"$\propto \chi^{-2/3}$ slope")
    ax2.set_xlabel(r"$\chi$")
    ax2.set_ylabel("Relative error to exact $c_3^{\\mathrm{bubble}}$")
    ax2.set_title(r"Finite-$\chi$ convergence of Eq. (16) to $c_3^{\mathrm{bubble}}$")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend()
    fig.tight_layout()
    save_det(fig, figs / "fig2_bubble_prefactors_and_convergence.png")

    # Fig 3: 1-loop mass operator f_1(chi; 0) vs high-chi c_1 chi^{2/3} and finite-r shift
    scan = t3["chi_scan"]
    chs = np.array([r["chi"] for r in scan])
    f1re = np.array([r["f1_over_chi23_re"] for r in scan])
    f1im = np.array([r["f1_over_chi23_im"] for r in scan])
    c1re, c1im = t3["c1_exact"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    ax1.semilogx(chs, f1re, "o-", label=r"$\mathrm{Re}\,f_1(\chi;0)/\chi^{2/3}$", lw=1.6, ms=4)
    ax1.semilogx(chs, f1im, "s-", label=r"$\mathrm{Im}\,f_1(\chi;0)/\chi^{2/3}$", lw=1.6, ms=4)
    ax1.axhline(c1re, color="C0", ls="--", alpha=0.7, label=rf"$\mathrm{{Re}}\,c_1={c1re:.4f}$")
    ax1.axhline(c1im, color="C1", ls="--", alpha=0.7, label=rf"$\mathrm{{Im}}\,c_1={c1im:.4f}$")
    ax1.set_xlabel(r"$\chi$")
    ax1.set_ylabel(r"$f_1(\chi;0) / \chi^{2/3}$")
    ax1.set_title(r"1-loop mass operator convergence to $c_1$")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(fontsize=8)

    ir = t3["finite_photon_mass_chi1"]
    rhos = np.array([r["rho"] for r in ir])
    diffs = np.array([r["abs_diff"] for r in ir])
    ir2 = t1["ir_finiteness_r2_chi100"]["checks"]
    r2_rhos = np.array([r["rho"] for r in ir2])
    r2_diffs = np.array([r["abs_diff"] for r in ir2])
    ax2.loglog(rhos, diffs, "o-", lw=1.8, label=r"$L=1$: $|f_1(1;\rho)-f_1(1;0)|$")
    ax2.loglog(r2_rhos, r2_diffs, "s-", lw=1.8, label=r"$L=3$ bub.: $|\Delta f_3^{\mathrm{bub}}(100;\rho)|$")
    ax2.loglog(rhos, np.sqrt(rhos) * (diffs[-1] / math.sqrt(rhos[-1])), ":", color="C0", alpha=0.6, label=r"$\propto \sqrt{\rho}$")
    ax2.loglog(r2_rhos, (r2_rhos ** 2) * (r2_diffs[0] / (r2_rhos[0] ** 2)), ":", color="C1", alpha=0.6, label=r"$\propto \rho^2$")
    ax2.set_xlabel(r"Photon mass ratio $\rho = \mu_\gamma / m$")
    ax2.set_ylabel("Difference from $\\rho=0$")
    ax2.set_title(r"Smooth $\mu_\gamma \to 0^+$ limits for $L=1$ and 2-bubble $L=3$")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(fontsize=8)
    fig.tight_layout()
    save_det(fig, figs / "fig3_oneloop_and_ir_limits.png")

    print("FIGURES OK: 3 PNGs generated.")


if __name__ == "__main__":
    main()
