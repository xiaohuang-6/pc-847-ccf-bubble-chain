# PC-847 — All-Order Bubble-Chain Prefactors, Entireness, 1-Loop Asymptotics, General $R_\xi$ IR Invariance, and Primary-Source Audit

**Partial result** for [PC-847 · Complete multi-loop high-chi scaling and non-perturbative asymptotics of QED in a constant crossed field](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000847) (`PC-000847`).

## Honest Scope & Prior Art

Accepted community submission [`#2322`](https://github.com/OpenRSI-Foundation/physics-commons/issues/2322) (Bo Chen, AI-checked, reviewed in [`#2342`](https://github.com/OpenRSI-Foundation/physics-commons/issues/2342) by Xinglang Zhang) already refuted Clause 1(i) at two loops in Feynman gauge ($\xi = 1$) by establishing $f_2(\chi; \rho m)/\ln(1/\rho) \to -(2/\pi)f_1(\chi;0) \neq 0$ as $\rho = \mu_\gamma/m \downarrow 0$. We also credit [`#16`](https://github.com/OpenRSI-Foundation/physics-commons/issues/16) (Mingzhe Li, proposal), [`#5549`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5549) (Ruogu Li, `\slashed` rendering fix), and [`#6222`](https://github.com/OpenRSI-Foundation/physics-commons/issues/6222) (Yue Ma, card update recording `#2322`).

This repository targets the **strictly open high-$\chi$ scaling questions** left untouched by `#2322` (see "Open from here" on the PC-847 listing):
1. **Theorem 1 (`scripts/prove_theorem_1.py`):** Exact all-order perturbative bubble-chain leading prefactors $c_L^{\mathrm{bubble}}$ for every $L = r + 1 \ge 3$ (supplying the missing prefactor of diagram `(3g)` in Milestone (b), $c_3^{\mathrm{bubble}} = e^{i\pi/6}\cdot 1.317430\times 10^{-3}$), **exact Wick-rotated positivity & all-$L$ non-cancellation proof** ($\chi_l = i x \implies \pi_i(i x) > 0$, $\frac{3}{2} < \pi_2(ix)/\pi_1(ix) < \frac{7}{4}$ by Chebyshev's inequality, exact phase quantization $\arg c_L^{\mathrm{bubble}} \equiv \frac{\pi}{6} + \frac{2\pi}{3}(L-3)\pmod{2\pi}$, and $(3/2)^r > 2r - 3$ for all $r \ge 2$, tightest margin $1/16$ at $L = 5$), exact $5:8$ polarization mode split at $L = 2$ ($c_2^{\mathrm{bubble}} = -i\frac{5+8}{18\pi\sqrt{3}}$), finite-$\chi$ convergence of Eq. (16) to $c_3^{\mathrm{bubble}}$, and fixed-$\chi$ $O(\rho^2)$ IR finiteness of the bubble-chain sector for all $L \ge 2$.
2. **Theorem 2 (`scripts/prove_theorem_2.py`):** Rigorous proof that $F_{\mathrm{bubble}}(g) = e^{i\pi/6} g^3 \sum_{k=0}^\infty |c_{k+3}^{\mathrm{bubble}}| (e^{2i\pi/3} g)^k$ is an **entire function of $g = \alpha\chi^{2/3}$ of exact order $\rho = 3/2$** (infinite radius of convergence, zero Borel obstruction, exact Stokes-ray type $\tau_{\mathrm{Stokes}} = \frac{2}{3}\tilde{M}_2^{3/2} = 0.008457$), Euler–Heisenberg small-$\chi_l$ limits ($-\frac{4}{45\pi}, -\frac{7}{45\pi}$), exact scalar $\widehat{\Pi}$ bubble-chain prefactors $c_1\left(\frac{2}{9\pi}\right)^{L-1}$, and reconciliation with MMF20 Eqs. (50), (54), (55), and (57).
3. **Theorem 3 (`scripts/prove_theorem_3.py`):** Exact Airy integration-by-parts equivalence between `arXiv:2003.06909v4` Eq. (11) and `arXiv:2109.00634v1` Eqs. (33a)–(33c), exact subleading $-\frac{5}{3\pi}\ln\chi$, $\operatorname{Im} c_{1,0} = \frac{5}{6}$, and spin-dependent $c_{1,s}\chi^{-2/3}$ coefficients, Schwinger $a_e = \frac{\alpha}{2\pi}$ and classical synchrotron $-\frac{5}{2\sqrt{3}}\chi$ weak-field limits, and $O(\sqrt{\rho\chi})$ finite-$\mu_\gamma$ convergence.
4. **Theorem 4 (`scripts/prove_theorem_4.py`):** General $R_\xi$ covariant-gauge extension showing that the two-loop tree-shell IR coefficient $-\frac{2}{\pi}f_1(\chi;0)$ is strictly $\xi$-independent across all covariant $R_\xi$ gauges (Landau, Feynman, Yennie), plus SymPy 4D classical-orbit and window-length $\frac{1}{2}\ln(1/\rho) + \frac{1}{6}\ln\chi$ verification.
5. **Theorem 5 (`scripts/audit_literature.py`):** Dynamic printed-PDF audit across 17 open PDFs (kept strictly outside the repository): 24 `checked_by_calculation` claims (zero hardcoded booleans) and 16 `manual_reading_only` entries.

**What remains strictly open:** Non-bubble 2-loop (`(2c)` + crossed-photon) exact $O(\alpha^2\chi^{2/3}\ln\chi)$ and finite parts, complete 3-loop vertex/crossed-photon electron diagrams, proving non-bubble dominance/suppression for all $L \ge 3$, and the full non-perturbative $g \gg 1$ QED limit.

## Reproduce

```bash
bash verify.sh
```

`verify.sh` refuses `python3 -O` and `PYTHONOPTIMIZE=1` (literal exit `2`), runs Theorems 1–4, the dynamic audit, figure generation, zero-warning ISO C++17 cross-check (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`), SHA-256 manifest verification (`manifest.json`), hygiene checks (`PYC_COUNT=0`, `LEAK_HITS=0`, balanced math delimiters, zero forbidden files), and the 36-test adversarial tamper suite (`scripts/tamper_test.py`).

## License & Provenance

Code is licensed under Apache-2.0; text and data are licensed under CC BY 4.0. Zero PDFs, `.tex` sources, or private files are redistributed. Git commits use GitHub's noreply identity.
