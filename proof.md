# Complete Proofs for PC-847 (Partial Result)

**Problem:** [PC-847 · Complete multi-loop high-chi scaling and non-perturbative asymptotics of QED in a constant crossed field](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000847) (`PC-000847`).

**Scope & honest status:** This submission is a **partial result** addressing the major **open high-$\chi$ scaling questions** left untouched after accepted submission `#2322` (Bo Chen, AI-checked, community review `#2342` by Xinglang Zhang) refuted Clause 1(i) at two loops in Feynman gauge. We explicitly credit `#16` (Mingzhe Li, problem proposal), `#2322` (two-loop Feynman-gauge IR logarithm $-2 f_1(\chi;0)/\pi \ln(1/r)$ and finite-$\chi$ witness $\chi = 10^8$), `#2342` (analytic proof of $\operatorname{Im} f_1(\chi;0) < 0$ for all $\chi > 0$ and detailed verification of `#2322`), `#5549` (Ruogu Li, KaTeX `\slashed` rendering fix), and `#6222` (Yue Ma, challenge recording `#2322` on the card). None of `#2322`'s main proof is claimed as new here.

**What remains strictly open (not claimed):** Complete evaluation of the non-bubble 2-loop (`(2c)` + crossed-photon) $O(\alpha^2\chi^{2/3}\ln\chi)$ and $O(\alpha^2\chi^{2/3})$ finite parts, complete 3-loop vertex/crossed-photon electron diagrams (`(3a)`, `(3b)`, etc.), proof that non-bubble topologies remain strictly subleading to $\chi^{-1/3} g^L$ at all $L \ge 3$, and the full non-perturbative $g \gg 1$ QED limit beyond the bubble-chain subclass.

---

### Conventions

We follow the exact PC-847 conventions ($\hbar = c = \varepsilon_0 = 1$, signature $(+,-,-,-)$, electron charge $-e$ with $e > 0$, $\alpha = e^2/(4\pi)$):

$$\chi = \frac{e}{m^3}\sqrt{-(F_{\mu\nu}p^\nu)^2}, \qquad \chi_l = \frac{e}{m^3}\sqrt{-(F_{\mu\nu}l^\nu)^2}, \qquad g = \alpha\chi^{2/3}.$$

The spin-averaged tree-shell 1PI invariant amplitude is $\mathcal{M}(\chi; \rho m) = \frac{1}{2}\sum_{s=1}^2 \bar{u}_{p,s} M(p; F, \rho m) u_{p,s} = m^2\sum_{L=1}^\infty \alpha^L f_L(\chi; \rho m)$ with photon-mass ratio $\rho = \mu_\gamma/m > 0$ (kept distinct from the bubble count $r = L - 1$). The photon polarization eigenvalues satisfy $\Pi_i(0, \chi_l) = \alpha m^2 \pi_i(\chi_l)$ ($i = 1, 2$) with $\operatorname{Im}\Pi_i(0, \chi_l) < 0$, and the Ritus functions are

$$f(\zeta) = i\int_0^\infty d\sigma\,e^{-i(\zeta\sigma + \sigma^3/3)}, \qquad f_1(\zeta) = \int_\zeta^\infty dz\left[f(z) - \frac{1}{z}\right],$$

with exact asymptotic constants (MMF20 Eq. (15) and Eq. (A.9)):

$$c_1 = e^{-i\pi/3}\,\frac{28\cdot 3^{1/6}}{27}\,\Gamma\!\left(\frac{2}{3}\right), \qquad K_{1,2} = e^{-i\pi/3}\,\frac{5 \mp 1}{6^{4/3}\sqrt{\pi}}\,\frac{\Gamma^2(2/3)}{\Gamma(13/6)}.$$

---

### Theorem 1 — Exact All-Order Perturbative Bubble-Chain Prefactors $c_L^{\mathrm{bubble}}$ ($L \ge 3$), Mode-Split $L=2$ Result, and Fixed-$\chi$ IR Finiteness

Starting from the exact Ritus proper-time representation of the bubble-chain contribution to the electron mass operator (MMF20 Eq. (16), setting $Z(l^2,\chi_l)=1$ first and treating $\widehat{\Pi}$ separately in Theorem 2), the $r$-bubble ($L = r+1 \ge 2$) dressed photon propagator with covariant photon mass $\mu_\gamma = \rho m > 0$ is

$$D_i^{(r)}(l^2, \chi_l; \mu_\gamma) = \frac{i}{l^2 - \mu_\gamma^2 + i0}\left[\frac{\Pi_i(l^2, \chi_l)}{l^2 - \mu_\gamma^2 + i0}\right]^r \qquad (i \in \{1, 2\}).$$

Note that because $\epsilon^{(i)}\cdot\epsilon^{(j)} = -\delta_{ij}$, the mode projector is $P_{\mu\nu}^{(i)} = -\epsilon_\mu^{(i)}\epsilon_\nu^{(i)}$, accounting for the $+i\Pi_i$ sign in front of $\epsilon_\mu^{(i)}\epsilon_\nu^{(i)}$ in MMF20 Eq. (A.6).

**Step 1 (Exact causal representation and fixed-$\chi$ IR finiteness).** Using the one-sided Fourier representation $\Pi_i(l^2, \chi_l) = \int_0^\infty d\tau_a\,\tilde{\Pi}_i(\tau_a, \chi_l)\,e^{i l^2 \tau_a}$ (MMF20 Eqs. (32), (A.12)), the $l^2$ integral evaluates *exactly* via Cauchy's residue theorem (closing in the upper half-plane when $T < 0$ gives $0$, and in the lower half-plane at the order-$(r+1)$ pole $l^2 = \mu_\gamma^2 - i0$ when $T > 0$):

$$\int_{-\infty}^\infty dl^2\,\frac{e^{-i l^2 T}}{(l^2 - \mu_\gamma^2 + i0)^{r+1}} = -2\pi i\,\theta(T)\,\frac{(-i T)^r}{r!}\,e^{-i\mu_\gamma^2 T}, \qquad T = \tau - \sum_{a=1}^r \tau_a.$$

The $\mu$-integral gives $\int_{-\infty}^\infty \frac{d\mu}{\mu+i0} e^{-i\mu s} = -2\pi i\,\theta(\operatorname{Re} s)$ with $s = \sigma(1+u)/(m^2\chi^{2/3}u^{1/3})$ and $\tau = s/u$. Since $s$ and $\tau$ share the same sign if and only if $u > 0$, the entire $u < 0$ region vanishes identically by causality. For $u > 0$ and $\sigma > 0$, changing variables to $\chi_l = u\chi/(1+u) \in (0, \chi)$ gives $\frac{du}{(1+u)^2} = \frac{d\chi_l}{\chi}$ and $\tau = \frac{\sigma\chi^{2/3}}{m^2\chi_l^{4/3}}(1 - \chi_l/\chi)^{-1/3}$.

For every fixed $\chi > 0$ and $r \ge 1$, the photon-mass factor satisfies $|e^{-i\rho^2 m^2 T}| = 1$ uniformly, while near $\chi_l \to 0^+$ the Euler–Heisenberg scaling $\pi_i(\chi_l) = O(\chi_l^2)$ yields $|\pi_i(\chi_l)|^r/\chi_l^{(4r+2)/3} = O(\chi_l^{(2r-2)/3})$ (bounded for $r = 1$ and vanishing for $r \ge 2$). Near $\sigma \to 0^+$, the factor $\sigma^{r-2}$ in the $\mathrm{Ai}_1$ term is integrable for all $r \ge 2$ (and regularized by $\theta(\tau - \tau_1)$ at $r = 1$, producing only $\ln(\chi/\chi_l)$). Thus by dominated convergence, $\lim_{\rho \downarrow 0} f_L^{\mathrm{bubble}}(\chi; \rho m) = f_L^{\mathrm{bubble}}(\chi; 0)$ exists and is smooth for every $L = r + 1 \ge 2$ and every fixed $\chi > 0$.

**Step 2 (Exact high-$\chi$ factorization for all $L = r + 1 \ge 3$).** At fixed $\chi_l = O(1)$ and $\sigma = O(1)$, we have $\tau \sim \chi^{2/3}/m^2 \to \infty$, whereas the inner polarization kernel $\tilde{\Pi}_i(\tau_a, \chi_l)$ has support at $\tau_a = O(m^{-2}\min(1, \chi_l^{-2/3}))$. Expanding $(\tau - \sum_a \tau_a)^r = \tau^r + \sum_{k=1}^r \binom{r}{k} \tau^{r-k}(-\sum_a \tau_a)^k$, each $k \ge 1$ term replaces a factor of $\tau$ by $\partial_{l^2}\Pi_i(0, \chi_l)/\Pi_i(0, \chi_l) = O(m^{-2}\chi_l^{-2/3})$, strictly suppressing it by $O(\chi^{-2k/3})$ relative to $k = 0$.

In the spin-averaged integrand of MMF20 Eq. (16), three terms appear:
- The constant `$1$` multiplying $\mathrm{Ai}_1(t)$ scales as $\alpha^{r+1}\chi^{(2r-2)/3} = O(\chi^{-1}\cdot\chi^{-1/3}g^{r+1})$ (suppressed by $\chi^{-1}$).
- The spin-dependent $\mathrm{Ai}(t)$ term vanishes upon spin averaging (and even for polarized electrons scales as $O(\chi^{-1})$ relative to the leading term).
- The two leading terms are the $\frac{l^2}{m^2}\frac{u^2+2u+2}{2u^2}\mathrm{Ai}_1(t)$ term (denoted III) and the $\left(\frac{u^2+2u+2}{1+u}\pm 1\right)(\chi/u)^{2/3}\mathrm{Ai}'(t)$ term (denoted II).

Collecting all factors in the $\chi_l = u\chi/(1+u)$ variable (with $1 - \chi_l/\chi \to 1$ and $(u/\chi)^{2/3} = (\chi_l/[\chi(\chi-\chi_l)])^{2/3} \to 0$ uniformly on compact sets of $\chi_l$, and integrable tails as $\chi_l \to 0^+$ and $\chi_l \to \infty$), both terms share the **exact same** mode integral:

$$\mathcal{I}_i^{(r)} := \int_0^\infty d\chi_l\,\frac{\big[\pi_i(\chi_l)\big]^r}{\chi_l^{(4r+2)/3}} \qquad (i = 1, 2).$$

Their $\sigma$-integrals are related by exact integration by parts using $\frac{d}{d\sigma} e^{-i\sigma^3/3} = -i\sigma^2 e^{-i\sigma^3/3}$:

$$\frac{(-i)^r}{r!}\int_0^\infty d\sigma\,\sigma^{r+1} e^{-i\sigma^3/3} = -\frac{r - 1}{r}\,\frac{(-i)^{r-1}}{(r-1)!}\int_0^\infty d\sigma\,\sigma^{r-2} e^{-i\sigma^3/3}.$$

Rotating $\sigma = 3^{1/3} e^{-i\pi/6} t^{1/3}$ evaluates the III $\sigma$-integral in closed form as $3^{(r-4)/3} e^{-i\pi(r-1)/6}\Gamma\!\left(\frac{r-1}{3}\right)$. Combining III (weight $1$ for both modes) with II (weight $2 + 1 = 3$ for mode $1$ and $2 - 1 = 1$ for mode $2$) gives $1 - 3\frac{r-1}{r} = \frac{3 - 2r}{r}$ for mode $1$ and $1 - \frac{r-1}{r} = \frac{1}{r}$ for mode $2$. Hence, for every integer $L = r + 1 \ge 3$:

$$\lim_{\chi\to\infty} \frac{f_L^{\mathrm{bubble}}(\chi; 0)}{\chi^{(2L-1)/3}} = c_L^{\mathrm{bubble}} = \frac{3^{(r-4)/3}\,(-i)^{r-1}\,e^{-i\pi(r-1)/6}}{2\pi\,(r-1)!}\,\Gamma\!\left(\frac{r-1}{3}\right)\!\left[\frac{3 - 2r}{r}\,\mathcal{I}_1^{(r)} + \frac{1}{r}\,\mathcal{I}_2^{(r)}\right].$$

**Theorem 1b (Wick-rotated positivity, exact phase quantization, and all-$L$ non-cancellation proof).** Rotating $\chi_l = e^{+i\pi/2} x$ ($x > 0$) and $s = e^{-i\pi/6} t$ in MMF20 Eq. (A.2) gives $\chi_l^{2/3} s\,ds = e^{+i\pi/3} e^{-i\pi/3} x^{2/3} t\,dt = x^{2/3} t\,dt$ and $-i s (v/\chi_l)^{2/3} = -t(v/x)^{2/3} < 0$. Throughout the first quadrant $\arg\chi_l \in [0, \pi/2]$, $\operatorname{Re}[-i s(v/\chi_l)^{2/3}] \le -\frac{1}{2}|s|(v/|\chi_l|)^{2/3} < 0$, so the contour rotation is free of singularities and arc contributions (vanishing as $|\chi_l|^{(2r-2)/3}$ at $0$ and $|\chi_l|^{-2(r+1)/3}$ at $\infty$). Consequently:

$$\pi_i(i x) = \frac{4 x^{2/3}}{3\pi}\int_4^\infty \frac{dv}{v^{13/6}}\,\frac{v + c_i}{\sqrt{v - 4}}\,g(v, x) > 0, \qquad g(v, x) = \int_0^\infty dt\,t\,e^{-t^3/3 - t(v/x)^{2/3}} > 0,$$

with $c_1 = -1$ and $c_2 = +2$. Because $h(v) = (v+2)/(v-1)$ and $g(v, x)$ are both strictly decreasing on $[4, \infty)$, Chebyshev's integral inequality proves the sharp uniform mode-ratio bound

$$\frac{3}{2} = \frac{K_2}{K_1} < \frac{\pi_2(i x)}{\pi_1(i x)} < \frac{7}{4} \qquad \text{for all } x \in (0, \infty).$$

Rotating $\mathcal{I}_i^{(r)}$ yields $\mathcal{I}_i^{(r)} = -i\,e^{-2i\pi(r-1)/3}\,\mathcal{R}_i^{(r)}$ with $\mathcal{R}_i^{(r)} := \int_0^\infty dx\,[\pi_i(ix)]^r/x^{(4r+2)/3} > 0$, whence **for every integer $L = r + 1 \ge 3$**:

$$c_L^{\mathrm{bubble}} = e^{i\pi/6 + 2i\pi(L-3)/3}\,\frac{3^{(r-4)/3}\,\Gamma\!\left(\frac{r-1}{3}\right)}{2\pi\,(r-1)!}\left[\frac{1}{r}\,\mathcal{R}_2^{(r)} - \frac{2r - 3}{r}\,\mathcal{R}_1^{(r)}\right].$$

Since $\mathcal{R}_2^{(r)}/\mathcal{R}_1^{(r)} > (3/2)^r$ and $(3/2)^r > 2r - 3$ holds for **every** integer $r \ge 2$ (margins: $5/4$ at $r=2$, $3/8$ at $r=3$, unique minimum $81/16 - 5 = 1/16 = 0.0625$ at $r=4$ [$L=5$], $19/32$ at $r=5$, and by induction $(3/2)^{r+1} > \frac{3}{2}(2r-3) = 3r - 4.5 > 2r - 1$ for all $r \ge 4$), we deduce two exact all-order theorems:
1. **Universal non-cancellation:** $c_L^{\mathrm{bubble}} \neq 0$ for **every** integer $L \ge 3$ (strictly positive bracket at every loop order).
2. **Exact phase quantization & positive-coefficient entire representation:** $\arg c_L^{\mathrm{bubble}} \equiv \frac{\pi}{6} + \frac{2\pi}{3}(L - 3) \pmod{2\pi}$ for all $L \ge 3$ (so $\operatorname{Re} c_L^{\mathrm{bubble}} \equiv 0$ and $\operatorname{Im} c_L^{\mathrm{bubble}} < 0$ for every $L \equiv 2 \pmod 3$: $L = 5, 8, 11, 14, \dots$), and $F_{\mathrm{bubble}}(g) = e^{i\pi/6}\,g^3 \sum_{k=0}^\infty |c_{k+3}^{\mathrm{bubble}}|\,\big(e^{2i\pi/3} g\big)^k$ has strictly positive coefficients in $w = e^{2i\pi/3} g$.

**Step 3 (Exact $L = 2$, $r = 1$ mode-resolved $5:8$ split).** At $r = 1$, substituting $\zeta = (v/\chi_l)^{2/3}$ into MMF20 Eq. (A.2) gives

$$\mathcal{I}_i^{(1)} = \int_0^\infty \frac{d\chi_l}{\chi_l^2}\,\pi_i(\chi_l) = \frac{2}{\pi}\,I_{v,i}\int_0^\infty d\zeta\,\zeta^{-1/2} f'(\zeta),$$

where $I_{v,1} = \int_4^\infty \frac{v-1}{v^{5/2}\sqrt{v-4}}\,dv = \frac{5}{12}$ and $I_{v,2} = \int_4^\infty \frac{v+2}{v^{5/2}\sqrt{v-4}}\,dv = \frac{8}{12}$ (via $u = 4/v$, yielding $\frac{1}{2} + \frac{c}{12}$), and rotating the $s$-integral in $f'(\zeta) = \int_0^\infty s e^{-i(\zeta s + s^3/3)}\,ds$ yields the *purely imaginary* exact integral

$$\int_0^\infty d\zeta\,\zeta^{-1/2} f'(\zeta) = \sqrt{\pi}\,e^{-i\pi/4}\int_0^\infty ds\,s^{1/2} e^{-i s^3/3} = -\frac{i\pi}{\sqrt{3}}.$$

Thus $\mathcal{I}_1^{(1)} = -\frac{5i}{6\sqrt{3}}$ and $\mathcal{I}_2^{(1)} = -\frac{4i}{3\sqrt{3}}$ (real parts identically zero), and multiplying by $\frac{1}{3\pi}$ (from $\frac{1}{2\pi}\int_{(\chi_l/\chi)^{2/3}}^1 \frac{d\sigma}{\sigma} = \frac{1}{3\pi}\ln\chi + O(1)$) reproduces Ritus's exact leading one-bubble coefficient with exact polarization decomposition:

$$c_2^{\mathrm{bubble}} = c_{2,1}^{\mathrm{bubble}} + c_{2,2}^{\mathrm{bubble}} = -i\,\frac{5}{18\pi\sqrt{3}} - i\,\frac{8}{18\pi\sqrt{3}} = -i\,\frac{13}{18\pi\sqrt{3}} \qquad \left(\frac{5}{13} + \frac{8}{13} = 1\right).$$

**Numerical table ($L = 3 \dots 14$, from `data/results_t1.json`, Wick-rotated vs real-axis cross-checked):**

| $L$ | $r$ | $\lvert c_L^{\mathrm{bubble}}\rvert$ | $\arg(c_L^{\mathrm{bubble}})$ | $\mathcal{R}_2^{(r)}/\mathcal{R}_1^{(r)}$ | $(3/2)^r$ | $2r-3$ | Margin | Wick vs real rel. diff |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | `1.3174296520e-03` | $+\pi/6$ | `2.71124` | `2.2500` | 1 | `1.2500` | `1.20e-06` |
| 4 | 3 | `7.0674913471e-06` | $+5\pi/6$ | `4.58362` | `3.3750` | 3 | `0.3750` | `7.40e-11` |
| 5 | 4 | `8.6940773922e-08` | $-\pi/2$ | `7.74380` | `5.0625` | 5 | `0.0625` | `7.62e-16` |
| 6 | 5 | `1.3927771780e-09` | $+\pi/6$ | `13.07905` | `7.5938` | 7 | `0.5938` | `2.24e-15` |
| 7 | 6 | `2.1066532385e-11` | $+5\pi/6$ | `22.08690` | `11.3906` | 9 | `2.3906` | `2.99e-15` |
| 8 | 7 | `2.8473066027e-13` | $-\pi/2$ | `37.29548` | `17.0859` | 11 | `6.0859` | `2.59e-15` |
| 9 | 8 | `3.4695042019e-15` | $+\pi/6$ | `62.97299` | `25.6289` | 13 | `12.6289` | `5.29e-15` |
| 10 | 9 | `3.8735661780e-17` | $+5\pi/6$ | `106.32532` | `38.4434` | 15 | `23.4434` | `1.28e-14` |
| 11 | 10 | `4.0174093076e-19` | $-\pi/2$ | `179.51803` | `57.6650` | 17 | `40.6650` | `1.78e-14` |
| 12 | 11 | `3.9117311543e-21` | $+\pi/6$ | `303.08981` | `86.4976` | 19 | `67.4976` | `2.50e-14` |
| 13 | 12 | `3.6045760160e-23` | $+5\pi/6$ | `511.71541` | `129.7463` | 21 | `108.7463` | `4.00e-14` |
| 14 | 13 | `3.1626009810e-25` | $-\pi/2$ | `863.93477` | `194.6195` | 23 | `171.6195` | `6.66e-14` |

At $L = 3$ (diagram `(3g)`), $c_3^{\mathrm{bubble}} = e^{i\pi/6}\,1.3174296520\times 10^{-3} = 1.140928334\times 10^{-3} + 6.587134624\times 10^{-4} i$. Direct finite-$\chi$ evaluation of Eq. (16) converges monotonically toward $c_3^{\mathrm{bubble}}$ as $O(\chi^{-2/3})$: relative error drops from `0.0865` ($\chi = 10^3$) to `0.0322` ($10^4$), `0.00874` ($10^5$), and `0.00210` ($10^6$). Fixed-$\chi$ IR finiteness at $\chi = 100, L = 3$ shows smooth $O(\rho^2)$ convergence: `7.80e-5` ($\rho=10^{-1}$), `1.62e-6` ($10^{-2}$), `1.90e-8` ($10^{-3}$), `1.91e-10` ($10^{-4}$). The negative control omitting $\mathrm{Ai}'$ (retaining only $\mathrm{Ai}_1$) fails by `333.7%` (`neg_IIIonly = 3.337`).

---

### Theorem 2 — Entireness (Exact Order $\rho = 3/2$), Infinite Radius of Convergence, Scalar $\widehat{\Pi}$ Chain, and MMF20 Resummation Reconciliation

**Part 2a (Uniform supremum and entireness).** From MMF20 Eq. (A.2), $\pi_i(\chi_l)$ is continuous on $(0, \infty)$ with small-$\chi_l$ Euler–Heisenberg asymptotics

$$\pi_1(\chi_l) = -\frac{4}{45\pi}\chi_l^2 + o(\chi_l^2), \qquad \pi_2(\chi_l) = -\frac{7}{45\pi}\chi_l^2 + o(\chi_l^2) \qquad (\chi_l \to 0^+),$$

and high-$\chi_l$ Ritus asymptotics $\pi_i(\chi_l) \sim K_i \chi_l^{2/3}$ ($\chi_l \to \infty$). Consequently $|\pi_i(\chi_l)|/\chi_l^{4/3}$ vanishes as $O(\chi_l^{2/3})$ at $0$ and as $O(\chi_l^{-2/3})$ at $\infty$, attaining a strictly finite positive supremum $M_i := \sup_{\chi_l > 0} |\pi_i(\chi_l)|/\chi_l^{4/3} < \infty$ with $M_2 > M_1 > 0$. Setting $J_i^{(2)} := \int_0^\infty |\pi_i(\chi_l)|^2 \chi_l^{-10/3}\,d\chi_l < \infty$, Hölder's inequality gives for every $r \ge 2$:

$$|\mathcal{I}_i^{(r)}| \le M_i^{r-2}\,J_i^{(2)}, \qquad |c_{r+1}^{\mathrm{bubble}}| \le \frac{3^{(r-4)/3}\,\Gamma\!\left(\frac{r-1}{3}\right)}{2\pi\,(r-1)!}\left[\frac{2r-3}{r} M_1^{r-2} J_1^{(2)} + \frac{1}{r} M_2^{r-2} J_2^{(2)}\right].$$

By Stirling's formula, $\frac{3^{r/3}\Gamma((r-1)/3)}{(r-1)!} M_2^r \sim C\,r^{-2r/3}\,(e^{2/3} M_2)^r$. Therefore the leading bubble-chain scaling series $F_{\mathrm{bubble}}(g) := \sum_{L=3}^\infty c_L^{\mathrm{bubble}} g^L$ has **infinite radius of convergence ($R = \infty$)** and is an **entire function of $g = \alpha\chi^{2/3}$** of exact order $\rho = 3/2$ and type bounded above by $\tau \le \frac{2}{3} M_2^{3/2}$ — with zero finite-distance singularities in $\mathbb{C}$ and no Borel obstruction (in sharp contrast to Dyson's $L!$ divergence in vacuum QED). Because $M_2 > M_1$ and $K_2/K_1 = 3/2$, mode $2$ exponentially dominates mode $1$ as $L \to \infty$, while at $L = 3, 4, 5$ the opposite-sign factor $(3-2r)/r$ competes with $(\mathcal{I}_2^{(r)}/\mathcal{I}_1^{(r)})$.

**Part 2b (Scalar/longitudinal $\widehat{\Pi}$ bubble chain).** Including $\widehat{\Pi}(l^2, \chi_l) \simeq \frac{\alpha}{3\pi}\ln\chi_l^{2/3} = \frac{2\alpha}{9\pi}\ln\chi_l$ (MMF20 Eq. (A.8)) replaces $\alpha \mapsto \alpha/(1 - \widehat{\Pi}) = \alpha\sum_{k=0}^\infty \widehat{\Pi}^k$ in the 1-loop amplitude, yielding the exact all-order scalar bubble-chain leading asymptotics $f_L^{\widehat{\Pi}}(\chi) \sim c_1 \left(\frac{2}{9\pi}\right)^{L-1} \chi^{2/3}\ln^{L-1}\chi$ ($L \ge 2$). Every mixed insertion $\widehat{\Pi}^a \Pi_i^b$ ($a \ge 1, b \ge 1, a+b = L-1$) is strictly suppressed by $\chi^{-2a/3}\ln^a\chi$ relative to $\chi^{-1/3} g^L$.

**Part 2c (Suprema, exact Stokes-ray type, and MMF20 reconciliation).** Verified directly in `data/results_t2.json` and `data/audit_report.json`:
- Real-axis suprema: $M_1 = 0.046476$ at $\chi_l^* = 3.249$, $M_2 = 0.079620$ at $\chi_l^* = 3.010$, giving order-$\rho=3/2$ type upper bound $\tau \le \frac{2}{3} M_2^{3/2} = 0.014978$.
- Wick-rotated imaginary-axis suprema: $\tilde{M}_1 = 0.032220$ at $x_1^* = 4.407$, $\tilde{M}_2 = 0.054394$ at $x_2^* = 4.041$, giving the exact positive-coefficient Stokes-ray type $\tau_{\mathrm{Stokes}} = \frac{2}{3}\tilde{M}_2^{3/2} = 0.008457$ (along $\arg g = -2\pi/3$).
- Zero-crossings of $\operatorname{Re}\pi_i(\chi_l)$: $\chi_l = 16.827$ (mode 1) and $14.394$ (mode 2); $\operatorname{Im}\pi_i(\chi_l) < 0$ strictly across $[0.15, 10^4]$ in float64 and at $\chi_l = 0.05, 0.1$ in 120-dps `mpmath.airyai`.
- Partial sums of $F_{\mathrm{bubble}}(g)$ converge super-exponentially: at $g = 1$, $F_{\mathrm{bubble}}(1) = 1.13481\times 10^{-3} + 6.62161\times 10^{-4} i$ with $|c_{14}^{\mathrm{bubble}}| = 3.16\times 10^{-25}$; even at $g = 5$, the $L = 14$ term is only $1.93\times 10^{-15}$.
- MMF20 Eq. (54)/(55)/(57) comparison: $C_1^{(III)} = -0.040033 - 0.47215 i$ (printed $-0.0395 - 0.472 i$), $C_2^{(III)} = -0.064002 - 0.70280 i$ (printed $-0.0634 - 0.703 i$), sum $-0.104035 - 1.17495 i$ (printed $-0.103 - 1.18 i$), and $\tilde{C}^{(III)} = 4.6218 + 0.5246 i$ (printed $4.65 + 0.530 i$); all five discrepancies (`AUD-10, 12, 14, 16, 22`, including Fig. 4's rounded `0.99` vs Eq. (50)'s `-0.995012`) are programmatically flagged in `data/audit_report.json`.

---

### Theorem 3 — Exact 1-Loop Electron Mass Operator, Airy IBP Equivalence of MMF20 & MF22, Spin Term, and Finite-$\mu_\gamma$ Limit

1. **Exact Airy IBP equivalence (MMF20 Eq. (11) $\equiv$ MF22 Eqs. (33a)–(33c)).** On the free mass shell $p^2 = m^2$, subtracting the integrands of MMF20 Eq. (11) and MF22 Eqs. (33a)–(33c) gives
   $$\Delta(u) = \frac{u}{(1+u)^3}\,f_1(z) + \frac{u(2-u)}{3(1+u)^3}\left(\frac{\chi}{u}\right)^{2/3} f'(z), \qquad z = \left(\frac{u}{\chi}\right)^{2/3}.$$
   Using $f_1'(z) = -f(z) + 1/z$ and $f''(z) = z f(z) - 1$, one verifies the exact total derivative $\frac{d}{du}\!\left[\frac{u^2}{2(1+u)^2} f_1(z)\right] = \frac{u}{(1+u)^3} f_1(z) - \frac{u}{3(1+u)^2} f''(z)$, and integrating the $f''(z)$ term by parts yields $\int_0^\infty \Delta(u)\,du \equiv 0$ identically (both real and imaginary parts, vanishing boundary terms at $u = 0, \infty$).
2. **High-$\chi$ expansion (spin-averaged and spin-dependent).**
   - Leading spin-averaged: $c_1 \chi^{2/3}$ with $c_1 = e^{-i\pi/3}\frac{28\cdot 3^{1/6}}{27}\Gamma(2/3)$.
   - Exact subleading logarithmic coefficient: using $f_1(z) = \ln z + \frac{2}{3}\gamma_E + \frac{1}{3}\ln 3 + \frac{i\pi}{3} + O(z)$ as $z \to 0$ (contributing $-\frac{2}{3\pi}\ln\chi$ and $+\frac{i}{3}$) and $f''(0) = -1$ in $\frac{1}{1+u}(\chi/u)^{2/3} f'(z)$ over $1 \ll u \ll \chi$ (contributing $-\frac{1}{\pi}\ln\chi$), together with $\frac{3}{2}\int_0^\infty z^{-2}[\mathrm{Ai}'(z)-\mathrm{Ai}'(0)]\,dz = \frac{3}{2}\int_0^\infty \mathrm{Ai}(z)\,dz = \frac{1}{2}$, we obtain total $O(\ln\chi)$ coefficient $-\frac{5}{3\pi}\ln\chi$ (purely real) and exact constant imaginary part $\operatorname{Im} c_{1,0} = \frac{1}{3} + \frac{1}{2} = \frac{5}{6}$. In MF22, the same $-\frac{5}{3\pi}$ arises as $-\frac{3}{2}\cdot\frac{2}{3\pi} - \frac{2}{3\pi} = -\frac{5}{3\pi}$.
   - Leading spin-dependent term (coefficient of $-2\gamma_s$): $c_{1,s}\chi^{-2/3}$ with $c_{1,s} = e^{+i\pi/3}\frac{2}{27\cdot 3^{1/6}}\Gamma(1/3)$, giving $O(\chi^{1/3})$ since $\gamma_s = O(\chi)$.
3. **Weak-field limits.** As $\chi \to 0^+$, the spin term reproduces Schwinger's exact anomalous magnetic moment $a_e = \frac{\alpha}{2\pi}$ via $\frac{1}{\pi}\int_0^\infty \frac{du}{(1+u)^3} = \frac{1}{2\pi}$, while $\operatorname{Im} f_1(\chi; 0)/\chi \to -\frac{5}{2\sqrt{3}}$, matching the classical synchrotron radiation rate $W = \frac{5\alpha m^2}{2\sqrt{3}p^0}\chi$.
4. **Finite photon-mass limit.** At fixed $\chi > 0$, $f_1(\chi; \rho m) \to f_1(\chi; 0)$ continuously as $\rho \downarrow 0$ with leading non-analytic cube-free scaling $O(\sqrt{\rho\chi})$: because $z_\rho = (u/\chi)^{2/3}(1 + \rho^2(1+u)/u^2)$ reaches $O(1)$ at $u_* = \rho^{3/2}\chi^{-1/2}$, integrating $(\chi/u)^{2/3}\,du$ over $(0, u_*)$ gives $3\chi^{2/3} u_*^{1/3} = 3\sqrt{\rho\chi}$.

   - **Numerical verification:** `c1_rel_err = 2.71e-5` ($\chi=10^8$), `c1_log = -0.53039 + 0.00022i` vs exact `-0.53052` ($10^5\to 10^6$), `c1_0 = -0.03906 + 0.83319i` (`Im` err vs `5/6` is `1.41e-4`), `spin_c1s_rel_err = 6.77e-6` ($\chi=10^8$), `schwinger_rel_err = 5.94e-5` ($\chi=10^{-3}$), `mmf20_mf22_ibp_diff = -1.66e-12 + 2.79e-12i`, `low_chi_im/chi = -1.4305` vs `-1.4434`, and `|diff(10^-3)|/|diff(10^-4)| = 3.140` vs $\sqrt{10} = 3.162$.

---

### Theorem 4 — General $R_\xi$ Covariant-Gauge Extension of the 2-Loop IR Logarithm & Classical-Orbit Verification

Extending `#2322` (which fixed Feynman gauge $\xi = 1$) to arbitrary covariant $R_\xi$ gauge $D_{\mu\nu}(l; \mu_\gamma, \xi) = \frac{-i}{l^2-\mu_\gamma^2+i0}\!\left[g_{\mu\nu} - (1-\xi)\frac{l_\mu l_\nu}{l^2 - \xi\mu_\gamma^2 + i0}\right]$:

1. **Vacuum on-shell counterterm.** $\delta Z_2^{\mathrm{IR}}(\mu_\gamma, \xi) = -\frac{3-\xi}{2\pi}\alpha\ln(m/\mu_\gamma)$ (Landau $\xi=0$: $-\frac{3}{2\pi}$; Feynman $\xi=1$: $-\frac{1}{\pi}$; Yennie $\xi=3$: $0$). Thus the internal counterterm contribution to $f_2(\chi; \rho m)/\ln(1/\rho)$ is $+\frac{3-\xi}{2\pi} f_1(\chi; 0)$.
2. **Exact longitudinal total-derivative cancellation on the outer rainbow.** Contracting the longitudinal photon $l_\mu l_\nu$ across the local 1-loop insertion via $\slashed{l} = S_c^{-1}(p) - S_c^{-1}(p-l)$ yields in position space the exact total derivative $\int_{-\infty}^0 d\tau_1 \int_0^\infty d\tau_2\,\partial_{\tau_1}\partial_{\tau_2}\Delta_L(x(\tau_2) - x(\tau_1)) = \Delta_L(0) - \Delta_L(\infty)$. Because $\Delta_L(z) \sim -\frac{i}{16\pi^2}\ln(\mu_\gamma^2 z^2)$ vanishes at the IR cutoff $\mu_\gamma^2 z^2 = 1$ for *any* power law $z^2 \sim c_\nu s^\nu$ ($\nu = 2$ in vacuum or $\nu = 4$ in a CCF), the longitudinal outer-rainbow shift equals $+\frac{\xi-1}{2\pi} f_1(\chi; 0)\ln(1/\rho)$ independently of $\chi$ and $\nu$. Summing with the counterterm cancels $\xi$ identically:
   $$\left(\frac{3-\xi}{2\pi}\right) + \left(-\frac{3}{\pi} + \frac{\xi-1}{2\pi}\right) = -\frac{2}{\pi} \qquad \text{for all } \xi \in \mathbb{R}.$$
3. **Explicit classical-orbit and window check.** Using the exact CCF orbit $(x_1-x_2)^2 = s^2 + \chi^2 s^4/12$ and $u_1\cdot u_2 = 1 + \chi^2 s^2/2$ (verified in 4D Minkowski coordinates with SymPy), the Feynman-gauge weight $(u_1\cdot u_2)/(x_1-x_2)^2 \cdot s\,ds$ yields slope ratio $3$ for $\chi > 0$ vs $1$ for $\chi = 0$, while the longitudinal weight $\frac{1}{2}\partial_s[\ln\Delta x^2] e^{-\rho^2\Delta x^2}\,ds$ yields slope ratio $1$ for all $\chi \ge 0$. The soft-rainbow window $\chi^{-2/3} \lesssim s \lesssim (\rho\chi)^{-1/2}$ has logarithmic length $\frac{1}{2}\ln(1/\rho) + \frac{1}{6}\ln\chi$, connecting `#2322`'s halved photon-mass logarithm directly to the Morozov–Ritus (1975) $\alpha^2\chi^{2/3}\ln\chi$ scaling.
4. **Nielsen complex pole-mass remark.** The physical pole mass $m_{\mathrm{pole}}^{(2)} = M^{(2)} + M^{(1)}\partial_{\slashed{p}} M^{(1)}$ is formally $\xi$-independent by the Nielsen identity; cancelling the vacuum $\delta Z_2(\xi)$ counterterm against $\delta Z_2(\xi)$ inside $\partial_{\slashed{p}} M_R^{(1)}$ leaves the gauge-invariant pole-mass IR structure (requiring real double nonlinear Compton emission cuts for physical IR-finite inclusive rates).

---

### Theorem 5 — Dynamic Primary-Source Printed-PDF Audit

`scripts/audit_literature.py` performs 24 dynamic `checked_by_calculation` audits (zero hardcoded booleans, flagging discrepancies programmatically) across `arXiv:2003.06909v4` (MMF20), `arXiv:2109.00634v1` (MF22), and the PC-847 card, alongside 16 `manual_reading_only` entries covering all 9 card sources plus 7 additional open strong-field QED PDFs (`2106.13720v2`, `1812.08673v2`, `2103.14637v1`, `1608.02261v1`, `2403.19034v3`, `2101.12111v2`, `1410.5478`). Exact findings and any flagged rounding/truncation discrepancies are reported verbatim in `data/audit_report.json`.
