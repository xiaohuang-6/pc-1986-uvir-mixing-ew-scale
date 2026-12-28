# PC-1986: Relevance of Quantum-Gravitational UV/IR Mixing to Stabilizing the Electroweak Scale

**Claim classification:** **`partial result`** (not a general no-go theorem for all quantum-gravitational UV/IR mixing proposals).

**Numerical certification note:** `python-flint`/Arb is not installed in this compute environment. All certified interval enclosures in this submission use **`mpmath.iv` interval arithmetic at 80 decimal digits of precision**, cross-checked against exact **SymPy 1.14.0** symbolic derivations and an independent single-threaded **C++17** numerical suite (`uvir_ew.cpp`).

---

## Executive Summary & Scope

The live Physics Commons problem `PC-001986` asks whether quantum-gravitational UV/IR mixing can account for $v \simeq 246\,\mathrm{GeV} \ll M_{\mathrm{Pl}}$ in the presence of a heavy Higgs-coupled sector generating additive $\delta m_H^2 H^\dagger H$ threshold corrections, and asks for: (i) a consistent low-energy model, (ii) the scaling of $m_H^2$ with physical heavy scales, (iii) stability as scales and allowed couplings vary without independent cancellations, and (iv) the origin of any essential intermediate scale.

We do **not** claim to exclude every conceivable nonlocal or quantum-gravitational mechanism. Instead, across the three primary UV/IR-mixing paradigms cited by `PC-1986` — causal-diamond Cohen–Kaplan–Nelson (CKN) cutoffs (`arXiv:2209.03305v1/v2`, `arXiv:hep-th/9803132v2`, `arXiv:1911.05778v1`, `arXiv:2107.03530v1`), gauged $P(X)$ Higgs classicalizers (`arXiv:2611.30764v1`, `arXiv:1607.07422v1`, `arXiv:2511.01739v4`), and Weak Gravity Conjecture (WGC) naturalness bounds (`arXiv:1904.08426v1`, `arXiv:1402.2287v2`), alongside the Snowmass review (`arXiv:2205.05708v1`) and noncommutative field theory context (`arXiv:1909.01365v1`) — we prove four quantitative theorems and audit all 12 open-access arXiv PDFs/e-prints:

1. **Theorem 1 (Higher-dimensional ADD–CKN phase diagram, brane/bulk dichotomy, and Higgs-width fixed points).** Using exact $D = 4+n$ Tangherlini bounds and bosonic thermal/zero-point phase-space coefficients, we evaluate the CKN cutoff at the Higgs-lifetime causal diamond $L_{\mathrm{IR}} = \Gamma_H^{-1}$ for $n = 0, \dots, 6$ and apply the compactification conditions ($L < R$ for Regime I; $L \ge R$ and $\Lambda_{\mathrm{bulk,IIa}} > R^{-1}$ for Regime IIa; $L \ge R$, $\Lambda_{\mathrm{bulk,IIa}} \le R^{-1}$, **and** $\Lambda_{4\mathrm{D}} \le R^{-1} = m_{\mathrm{KK},1}$ for Regime IIb/4D; otherwise marked **`crossover_unresolved`**) at every inferred scale and at every fixed point using its own lifetime $L^* = 1/\Gamma_H(m_H^*)$. At $M_D = 10^9\,\mathrm{GeV}$ ($g_\star = 1$), brane-localized radiation gives $\Lambda_{\mathrm{brane}} = 4.375 \times 10^6\,\mathrm{GeV}$ ($n=1$, Regime I) and falls into the 4D regime for all $n \ge 2$ ($\Lambda_{\mathrm{brane}} = 2.475 \times 10^8\,\mathrm{GeV}$), while bulk radiation stays strictly above $2\,\mathrm{TeV}$ for all $n = 1, \dots, 6$ ($\Lambda_{\mathrm{bulk}} \ge 6.893 \times 10^4\,\mathrm{GeV}$). At $g_\star^{\mathrm{SM}} = 106.75$ and $n = 6$, the naive 4D Regime IIb value ($7.700 \times 10^7\,\mathrm{GeV}$) is **$16.49\times m_{\mathrm{KK},1}$** and is **withdrawn**: the continuum limiting formulas mark this point **`crossover_unresolved`**, while solving the discrete $T^6$ Kaluza–Klein thermal sum ($m_{\max} = 1200$) yields $\Lambda_{\mathrm{bulk}}^{\mathrm{disc\text{-}KK}} = 4.406 \times 10^6\,\mathrm{GeV}$ ($0.9435\,m_{\mathrm{KK},1}$). Achieving $\Lambda_{\mathrm{bulk}}^{\mathrm{act}}/(4\pi) = m_H^{\mathrm{obs}}$ ($g_\star = 1$) requires an unexplained intermediate scale: Regime I is admissible for $n = 1\text{–}3$ ($1.838 \times 10^6$, $2.750 \times 10^5$, and $9.263 \times 10^4\,\mathrm{GeV}$, the last near the $L=R$ crossover), whereas for $n = 4\text{–}6$ Regime I is formal only and Regime IIa is the admissible branch, giving **$65.41$, $39.64$, and $27.39\,\mathrm{TeV}$** ($6.541 \times 10^4$, $3.964 \times 10^4$, and $2.739 \times 10^4\,\mathrm{GeV}$). Self-consistent fixed-$\lambda$ linear roots scale linearly with $M_D$ in Regimes I and IIa (at $M_D = 10^9\,\mathrm{GeV}$, $c_{\Gamma,\mathrm{PDG}}$: Regime I for $n = 1\text{–}2$ and **Regime IIa** for $n = 3\text{–}6$; at $M_D = M_{\mathrm{Pl}}$, $b\bar b$ branch: **Regime IIb/4D** for all $n = 0\text{–}6$ at $1.461 \times 10^{12}\,\mathrm{GeV}$, verified $\Lambda_{4\mathrm{D}} R = 1.200 \times 10^{-6} \le 1$), while fixed-$v$ ($WW/ZZ$) slopes are $\gamma_{WW} = 6/(n+4)$ in Regimes I/IIa and $3/2$ in IIb/4D (with no candidate root entering `crossover_unresolved`).
2. **Theorem 2 (Heavy-sector 1-loop threshold scaling and Blinov–Draper depleted DOS).** For a heavy real singlet scalar $-\frac{1}{2}\kappa_S S^2 H^\dagger H$, the 4D spherical hard-cutoff integral scales as $\Delta m_H^2 \simeq \frac{\kappa_S \Lambda^4}{64\pi^2 M_S^2}$ for $M_S \gg \Lambda$ (and $\frac{\kappa_S \Lambda^2}{32\pi^2}$ for $M_S \ll \Lambda$). In the Blinov–Draper depleted-DOS prescription (`arXiv:2107.03530v1` Eq. (33), which specifies the depletion in terms of single-particle energy $\epsilon = \sqrt{k^2 + M_S^2}$), keeping a spatial-momentum weight $w(k)$ and unrestricted Euclidean frequency $\omega_E$ are **extra assumptions**: strictly within that spatial-momentum-weighted regulated loop, $J(0; n) = \frac{3n}{2(3n-2)}$ ($3/4$ at $n=2$) and $J(x; n) \sim \frac{n}{3(n-1)x}$ give $\Delta m_H^2/\kappa_S \sim \frac{2}{24\pi^2}\hat\epsilon^3/M_S$ and $M_S \gtrsim 1.374 \times 10^{17}\,\mathrm{GeV}$. Applying the $n=2$ depletion weight instead to single-particle energy $\epsilon = \sqrt{k^2 + M_S^2}$ (still with unrestricted $\omega_E$, UV cutoff $\epsilon \le M_{\mathrm{Pl}}$, and no 4D Lorentz-invariant UV counterterm matching) changes the heavy-mass scaling for $\hat\epsilon \le M_S \ll M_{\mathrm{Pl}}$ to $J_\epsilon(x; 2) = \frac{2}{15} x^{-4}$, i.e., $\Delta m_H^2/\kappa_S \simeq \frac{1}{60\pi^2}\hat\epsilon^6/M_S^4$, lowering the threshold bound to **$M_S \gtrsim 1.283 \times 10^{10}\,\mathrm{GeV}$** ($5.270 \times 10^{-9} M_{\mathrm{Pl}}$; contrasted with $M_S \gtrsim 1.60 \times 10^{12}\,\mathrm{GeV}$ for the 4D spherical cutoff at $\Lambda = \hat\epsilon$).
3. **Theorem 3 (Gauged $P(X)$ Higgs classicalizer audit, `Ein` counterexample, and $\mathcal{K}(\zeta, X)$ normalized operators).** Symbolic SymPy verification of `arXiv:2611.30764v1` uncovers two errata: printed Eq. (B.10) misses a factor of $1/4$ on $\delta\rho_Z^4/\Lambda_B^4$ (`printed/exact = 4`), and printed Eq. (3.39) misses a factor of $1/2$ in the exponent $e^{-\frac{1}{2}Z(3r_0/\ell_\ast)^2}$ (`printed/exact = 2`). All 23 terms of Eqs. (B.11)–(B.12) match identically. We evaluate the omitted integration constant $c_0 = \Gamma(1/4)^2/(2\sqrt{\pi}) = 3.70814935460274383687\ldots$ (`mpmath.iv` width `2.530e-80`) and explicitly distinguish what the radial equation fixes ($\bar\rho'(r) = +u(x)\Lambda_\ast^2 > 0$ for $\mathcal{E} > 0$, `arXiv:2611.30764v1` Eqs. (2.5) and (3.27)) from the assumed boundary condition ($\bar\rho(\infty) = v$ forces a zero crossing when $\mathcal{E} > 0$, whereas $\bar\rho(0) = 0$ keeps $\bar\rho > 0$ with $\bar\rho(\infty) = c_0 R_V\Lambda_\ast^2 \gg v$). We construct an entire, strictly increasing counterexample $a_p(\zeta) = p\,\mathrm{Ein}(\zeta)$ ($p > 1$; tested at $p = 2$) and verify suppression of the **three tested background-controlled ratios** ($M_{A,\mathrm{cov}}^{\mathrm{eff}}/\Lambda_B$, $M_{\mathrm{imp}}/\Lambda_B$, and $\frac{1}{4}g^4\bar\rho^4/\Lambda_\ast^4$) both on the original reversed-source example ($\mathcal{E} < 0$, $\bar\rho' < 0$, assumed $\bar\rho(\infty) = v$) and on a regular core patch with the **exact source sign** of `arXiv:2611.30764v1` ($\mathcal{E} > 0$, $\bar\rho' > 0$, assumed $\bar\rho(0) = 0$, $x \in [10^{-5}, 0.5]$; $\bar\rho(\infty) \gg v$), refuting the universal claim on printed p. 16 for those ratios (we explicitly do **not** test the full 23-term fluctuation vertex set of Eqs. (B.11)–(B.12) with higher $a_p^{(k)}$ derivatives or the zero-crossing branch with $\mathcal{E} > 0, \bar\rho(\infty) = v$). We state explicit physics caveats (vacuum dim-6 operator $H^\dagger H F^2/\Lambda_A^2$, dielectric charge screening $g(\bar\rho) \to 0$, $\Lambda_A/(p\Lambda_\ast)$ dependence of the $M_{\mathrm{imp}}/\Lambda_B$ bound, and absence of $m_H^2$ stabilization). For $\mathcal{K}(\zeta, X)$ ($a = 0$), we retain $M_{A,\mathrm{cov}}^{\mathrm{eff}}/(\sqrt{\mathcal{K}_X}\,\Lambda_\ast) = g_0\bar\rho/\Lambda_\ast$ strictly as a formal algebraic ratio, **withdraw** the universal shell bound $\Delta r \le 2\ell_\ast/g_0$, and derive in SymPy the canonically normalized quadratic and interaction operators (including anisotropic $Z_r$, $c_{s,r}$, and field-dependent $f'(\bar\zeta),\ldots,f''''(\bar\zeta)$ vertices) for $\mathcal{K}(\zeta, X) = X - f(\zeta)X^2$ across five inward RK4 ODE benchmark profiles (`max_zeta = 13.948 < 200` for $e^\zeta$).
4. **Theorem 4 (WGC magnetic cutoff bounds and Barbieri–Giudice sensitivities).** For `arXiv:1904.08426v1` (scalar and fermionic WGC models), we derive the exact Euler sum rules $\Delta_{m_\Phi^2} + \Delta_{m^2} = 1$ and $-\Delta_{m_N} + \Delta_{m_L} + \Delta_{m_{\chi_1}} = 2$, the quadratic lower bound $\Delta_{m_{\chi_1}} > 4m_{\chi_1}^2/(y^2 v^2)$, the exact constrained optimum on $\xi/\eta = c_{\mathrm{loop}}$ ($\Delta_{m_{\chi_1}}^* = 1 + 2\sqrt{c_{\mathrm{loop}}}/(1+c_{\mathrm{loop}})$ for $c_{\mathrm{loop}} < 3 - 2\sqrt{2}$), and the AM–GM magnetic-scale vs. fine-tuning trade-off. For unit-charge Dirac neutrinos under an unbroken long-range $U(1)_{B-L}$ force, the electric WGC requires $m_\nu \lesssim g_{B-L} M_{\mathrm{Pl}}$ (dropping $\sqrt{2}$); conditionally on an unbroken long-range $B-L$ force and the conjectured magnetic WGC cutoff $\Lambda_{\mathrm{mag}} \lesssim g_{B-L} M_{\mathrm{Pl}}$, Eöt-Wash limits imply $\Lambda_{\mathrm{mag}} \lesssim 2.435 \times 10^{-6}\,\mathrm{GeV}$ (reduced $M_{\mathrm{Pl}}$).

---

## Conventions and Input Parameters

We use signature $(+,-,-,-)$ in Theorem 3 (matching `arXiv:2611.30764v1`), Euclidean momentum integrals in Theorem 2, and PDG reference constants (identical in `uvir_ew.cpp` and `verify.py`):

- Reduced Planck mass: $M_{\mathrm{Pl}} \equiv (8\pi G_N)^{-1/2} = 2.435363195461419 \times 10^{18}\,\mathrm{GeV}$; full Planck mass $M_{\mathrm{Pl}}^{\mathrm{full}} = G_N^{-1/2} = 1.2208901286 \times 10^{19}\,\mathrm{GeV}$.
- Electroweak scale: $v = (\sqrt{2} G_F)^{-1/2} = 246.219650794\,\mathrm{GeV}$, $G_F = 1.1663787 \times 10^{-5}\,\mathrm{GeV}^{-2}$, $m_H^{\mathrm{obs}} = 125.25\,\mathrm{GeV}$, $m_W = 80.377\,\mathrm{GeV}$, $m_Z = 91.1876\,\mathrm{GeV}$.
- Higgs total width: $\Gamma_H^{\mathrm{PDG}} = 4.07 \times 10^{-3}\,\mathrm{GeV}$ ($L_{\mathrm{PDG}} = 1/\Gamma_H^{\mathrm{PDG}} = 245.700\,\mathrm{GeV}^{-1}$); $\Gamma_H^{\mathrm{KP}} = 4.0 \times 10^{-3}\,\mathrm{GeV}$ (from `arXiv:2209.03305v2`, Eq. (4), p. 3).
- SM relativistic degrees of freedom: $g_\star^{\mathrm{SM}} = 106.75$.

---

## Theorem 1: Higher-Dimensional ADD–CKN Phase Diagram and Higgs-Width Fixed Points

### 1.1 Exact $D = 4 + n$ gravitational and phase-space bounds

Consider $D = 4 + n$ spacetime dimensions ($d = 3 + n$ spatial dimensions) compactified on an $n$-torus $T^n$ of common radius $R$ and volume $V_n = (2\pi R)^n$, with Planck-mass relation

$$M_{\mathrm{Pl}}^2 = M_D^{n+2} V_n.$$

Let $\Omega_k = 2\pi^{(k+1)/2}/\Gamma((k+1)/2)$ be the area of the unit $S^k \subset \mathbb{R}^{k+1}$. For one bosonic degree of freedom in $d$ spatial dimensions, the thermal energy density, thermal entropy density, and hard-$d$-momentum zero-point energy density are:

$$\kappa_E^{\mathrm{th}}(d) = \frac{\Omega_{d-1}}{(2\pi)^d}\,\Gamma(d+1)\,\zeta(d+1), \qquad \kappa_S^{\mathrm{th}}(d) = \frac{d+1}{d}\,\kappa_E^{\mathrm{th}}(d), \qquad \kappa_E^{\mathrm{zpe}}(d) = \frac{\Omega_{d-1}}{2(2\pi)^d (d+1)}.$$

The $(4+n)$-dimensional Tangherlini Schwarzschild radius $r_S$ of a static mass $E$ satisfies $E = \frac{n+2}{2}\Omega_{n+2} M_D^{n+2} r_S^{n+1}$, and the Bekenstein–Hawking entropy of a horizon of radius $L$ is $S_{\mathrm{BH}}(L) = 2\pi \Omega_{n+2} (M_D L)^{n+2}$. For $n=0$, $\Omega_2 = 4\pi$ recovers $r_S = 2 G_4 E$ and $S_{\mathrm{BH}} = 4\pi L^2/(4 G_4)$ identically (verified in SymPy).

Requiring $r_S(E) \le L$ and $S_{\mathrm{EFT}}(L) \le S_{\mathrm{BH}}(L)$ in a causal diamond of size $L$ yields four exact scaling regimes depending on whether $L \lessgtr R$ and whether radiation propagates in the bulk ($D = 4+n$) or on the 3-brane ($d=3$):

1. **Bulk Regime I ($L < R$):** $E = \kappa_E L^3 V_{\mathrm{ball},n}(L) \Lambda^{n+4}$ (using the $d$-box convention $E = \kappa_E L^{n+3}\Lambda^{n+4}$), yielding
   $$\Lambda_{\mathrm{bulk,I}} = c_{E,\mathrm{I}}\, M_D (M_D L)^{-\frac{2}{n+4}}, \qquad c_{E,\mathrm{I}} = \left(\frac{(n+2)\Omega_{n+2}}{2 g_\star \kappa_E(3+n)}\right)^{\frac{1}{n+4}}.$$
   The entropy bound gives $\Lambda_{S,\mathrm{bulk,I}} = c_{S,\mathrm{I}}\, M_D (M_D L)^{-1/(n+3)}$ with $c_{S,\mathrm{I}} = (2\pi \Omega_{n+2}/(g_\star \kappa_S(3+n)))^{1/(n+3)}$, strictly weaker than the energy bound for $M_D L \gg 1$.
2. **Bulk Regime IIa ($L \ge R$ and $\Lambda_{\mathrm{bulk,IIa}} > R^{-1}$):** The energy in a 3-box times $T^n$ is $E_{\mathrm{IIa}} = g_\star \kappa_E(3+n) L^3 V_n \Lambda^{n+4}$. Inserting this into the 4D Schwarzschild condition $r_{S,4} = E_{\mathrm{IIa}}/(4\pi M_{\mathrm{Pl}}^2) \le L$ and substituting $M_{\mathrm{Pl}}^2 = M_D^{n+2} V_n$, the compactification volume **$V_n$ cancels identically** (verified symbolically in SymPy):
   $$\Lambda_{\mathrm{bulk,IIa}} = c_{E,\mathrm{IIa}}\, M_D (M_D L)^{-\frac{2}{n+4}}, \qquad c_{E,\mathrm{IIa}} = \left(\frac{4\pi}{g_\star \kappa_E(3+n)}\right)^{\frac{1}{n+4}}.$$
   The logarithmic exponent is $\partial_{\ln L} \ln \Lambda_{\mathrm{bulk,IIa}} = -2/(n+4)$ identically.
3. **Bulk Regime IIb ($L \ge R$, $\Lambda_{\mathrm{bulk,IIa}} \le R^{-1}$, and $\Lambda_{4\mathrm{D}} \le R^{-1} = m_{\mathrm{KK},1}$):** Only when the returned 4D CKN cutoff $\Lambda_{4\mathrm{D}} = (4\pi/(g_\star \kappa_E(3)))^{1/4} \sqrt{M_{\mathrm{Pl}}/L}$ itself stays at or below the first Kaluza–Klein mass $m_{\mathrm{KK},1} = R^{-1}$ are all KK modes consistently decoupled; if instead $\Lambda_{\mathrm{bulk,IIa}} \le R^{-1} < \Lambda_{4\mathrm{D}}$, the limiting continuum formulas fail and the point is marked **`crossover_unresolved`** (`null` in JSON; no 4D cutoff is returned).
   For points in this crossover gap, we additionally solve the exact **discrete $T^n$ bosonic KK thermal energy-density sum** directly:
   $$\rho_{\mathrm{KK}}(T) = \frac{g_\star T^4}{2\pi^2} \sum_{\vec\ell \in \mathbb{Z}^n} I\!\left(\frac{|\vec\ell|}{TR}\right) = \frac{4\pi M_{\mathrm{Pl}}^2}{L^2}, \qquad I(a) = \int_0^\infty \frac{t^2\sqrt{t^2 + a^2}}{e^{\sqrt{t^2 + a^2}} - 1}\,dt$$
   (evaluated up to $|\vec\ell|^2 \le m_{\max} = 1200$ using dynamic-programming torus shell degeneracies and smooth substitution $u = \sqrt{t^2 + a^2} - a = s^2$ with Gauss–Legendre quadrature, cross-checked independently in `verify.py`).
4. **Brane Regime I ($L < R$):** Radiation lives in $d=3$ ($E = g_\star \kappa_E(3) L^3 \Lambda^4$) while gravity is $(4+n)$-dimensional, giving
   $$\Lambda_{\mathrm{brane,I}} = \left(\frac{(n+2)\Omega_{n+2}}{2 g_\star \kappa_E(3)}\right)^{1/4} M_D (M_D L)^{\frac{n-2}{4}}.$$
   For $n \ge 2$, $\Lambda_{\mathrm{brane,I}} \ge \mathcal{O}(M_D)$ grows with $L$ (no IR suppression!). For $L \ge R$, brane radiation enters **Brane Regime II (4D)** with $\Lambda_{\mathrm{brane,II}} = \Lambda_{4\mathrm{D}}$.

The exact crossover scale where $R(M_D) = L$ is $M_D^{\mathrm{cross}} = \left[M_{\mathrm{Pl}}^2 / (2\pi L)^n\right]^{1/(n+2)}$.

### 1.2 Quantitative table at $M_D = 10^9\,\mathrm{GeV}$, $L = L_{\mathrm{PDG}} = 245.70\,\mathrm{GeV}^{-1}$ and admissibility of inferred scales

Data from `data/slurm_add_ckn.json` (thermal bosonic coefficients, $g_\star = 1$ unless noted; `F` = formal branch root violating compactification condition, `A` = admissible, `*` = near crossover with $L/R \in (0.1, 10)$ or $\Lambda_{\mathrm{IIa}} R \in (0.1, 10)$, where limiting box/torus formulas receive $\mathcal{O}(1)$ finite-size/KK-threshold corrections):

| $n$ | $R^{-1}$ [GeV] | Bulk reg. ($g_\star=1$) | $\Lambda_{\mathrm{bulk}}^{\mathrm{act}}$ [GeV] | Brane reg. | $\Lambda_{\mathrm{brane}}^{\mathrm{act}}$ [GeV] | $M_D^{\mathrm{cross}}$ [GeV] | $M_D^{\mathrm{nat,I}}$ [GeV] (status) | $M_D^{\mathrm{nat,IIa}}$ [GeV] (status) | $R^{-1}(M_D^{\mathrm{nat,act}})$ [GeV] |
| ---: | ---: | :---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: |
| 0 | — | 4D\_IIb | $2.475\times 10^8$ | 4D\_II | $2.475\times 10^8$ | $2.435\times 10^{18}$ | $9.848\times 10^7$ (4D eff.) | $9.848\times 10^7$ (4D eff.) | — |
| 1 | $1.059\times 10^{-9}$ | I | $6.893\times 10^4$ | brane\_I | $4.375\times 10^6$ | $1.566\times 10^{11}$ | $1.838\times 10^6$ (A) | $2.446\times 10^6$ (F) | $6.576\times 10^{-18}$ |
| 2 | $2.580\times 10^0$ | IIa | $2.931\times 10^5$ | 4D\_II | $2.475\times 10^8$ | $3.972\times 10^7$ | $2.750\times 10^5$ (A) | $3.934\times 10^5$ (F) | $1.951\times 10^{-7}$ |
| 3 | $3.471\times 10^3$ | IIa | $9.226\times 10^5$ | 4D\_II | $2.475\times 10^8$ | $2.764\times 10^5$ | $9.263\times 10^4$ (A\*) | $1.333\times 10^5$ (F) | $6.582\times 10^{-4}$ |
| 4 | $1.273\times 10^5$ | IIa | $2.164\times 10^6$ | 4D\_II | $2.475\times 10^8$ | $1.007\times 10^4$ | $4.635\times 10^4$ (F) | **$6.541\times 10^4$** (A) | $6.736\times 10^{-2}$ |
| 5 | $1.105\times 10^6$ | IIa\* | $4.175\times 10^6$ | 4D\_II | $2.475\times 10^8$ | $9.457\times 10^2$ | $2.894\times 10^4$ (F) | **$3.964\times 10^4$** (A) | $7.602\times 10^{-1}$ |
| 6 | $4.670\times 10^6$ | IIa\* | $7.030\times 10^6$ | 4D\_II | $2.475\times 10^8$ | $1.604\times 10^2$ | $2.068\times 10^4$ (F) | **$2.739\times 10^4$** (A) | $3.856\times 10^0$ |

**Key consequences (refuting `arXiv:2209.03305v2` Eq. (6) at $M_D = 10^9\,\mathrm{GeV}$):**
- At $n = 0$ with $\Gamma_H^{\mathrm{KP}} = 4.0 \times 10^{-3}\,\mathrm{GeV}$, $\Lambda_{4\mathrm{D}}^{\mathrm{unit}} = \sqrt{M_{\mathrm{Pl}} \Gamma_H^{\mathrm{KP}}} = 9.870 \times 10^7\,\mathrm{GeV}$. The ratio quoted as `"11 orders of magnitude"` on `arXiv:2209.03305v2` p. 3 is the **linear** ratio $\Lambda/M_{\mathrm{Pl}} = 4.053 \times 10^{-11}$; the **quadratic** Higgs-mass-squared ratio is $(\Lambda/M_{\mathrm{Pl}})^2 = 1.642 \times 10^{-21}$.
- At $M_D = 10^9\,\mathrm{GeV}$, brane radiation obeys the **brane/bulk dichotomy**: for $n = 1$ it sits at $4.375 \times 10^6\,\mathrm{GeV}$ ($L_{\mathrm{PDG}}/R = 2.603 \times 10^{-7}$, $R = 0.186\,\mu\mathrm{m}$), and for all $n \ge 2$ it sits in the 4D regime at $2.475 \times 10^8\,\mathrm{GeV}$ (or $7.700 \times 10^7\,\mathrm{GeV}$ at $g_\star^{\mathrm{SM}} = 106.75$).
- Even assuming bulk radiation, $\Lambda_{\mathrm{bulk}}^{\mathrm{act}} \ge 6.893 \times 10^4\,\mathrm{GeV}$ ($n=1$) and $\ge 2.931 \times 10^5\,\mathrm{GeV}$ ($n=2$, or $1.346 \times 10^5\,\mathrm{GeV}$ at $g_\star^{\mathrm{SM}}$) — strictly exceeding $2\,\mathrm{TeV}$ for all $n = 1, \dots, 6$ where continuum formulas apply. **Crossover resolution at $M_D = 10^9\,\mathrm{GeV}$ (rev-2):** at $g_\star = 1$, $n = 5$ ($\Lambda_{\mathrm{bulk,IIa}} R = 3.777$) and $n = 6$ ($\Lambda_{\mathrm{bulk,IIa}} R = 1.505$) lie close to the IIa $\leftrightarrow$ IIb crossover ($\Lambda R = 1$), so pure torus-limit coefficients carry $\mathcal{O}(1)$ KK-threshold corrections. At $g_\star^{\mathrm{SM}} = 106.75$ and $n = 6$ ($R^{-1} = 4.670 \times 10^6\,\mathrm{GeV}$), $\Lambda_{\mathrm{bulk,IIa}} = 4.406 \times 10^6\,\mathrm{GeV} \le R^{-1}$ while the naive 4D Regime IIb value $\Lambda_{4\mathrm{D}} = 7.700 \times 10^7\,\mathrm{GeV} = \mathbf{16.488\,m_{\mathrm{KK},1}}$ violates decoupling. We therefore **withdraw** $7.700 \times 10^7\,\mathrm{GeV}$ and mark `regime_bulk_gSM_1e9 = "crossover_unresolved"` (`Lambda_bulk_actual_gSM_1e9 = null`). Solving the discrete $T^6$ KK thermal sum directly (`solve_discrete_kk_T`, $m_{\max} = 1200$) yields $\Lambda_{\mathrm{bulk}}^{\mathrm{disc\text{-}KK}}(g_\star^{\mathrm{SM}}) = 4.406456 \times 10^6\,\mathrm{GeV}$ (**$0.9435\,m_{\mathrm{KK},1}$**, vs. continuum IIa $4.406456 \times 10^6\,\mathrm{GeV}$) and $\Lambda_{\mathrm{bulk}}^{\mathrm{disc\text{-}KK}}(g_\star = 1) = 7.029617 \times 10^6\,\mathrm{GeV}$ (vs. continuum IIa $7.029529 \times 10^6\,\mathrm{GeV}$); the close match to continuum IIa arises from the rapid growth of $T^6$ lattice shell degeneracies ($12, 60, 160, 252, \dots$), so Boltzmann-tail KK modes still dominate the energy density just below $T = m_{\mathrm{KK},1}$. All other $n = 1\text{–}5$ entries at $M_D = 10^9\,\mathrm{GeV}$ ($g_\star = 1$ and $g_\star^{\mathrm{SM}}$) remain validly in Regimes I ($n=1$) or IIa ($n=2\text{–}5$), with $\Lambda_{4\mathrm{D}} R \in [2.22 \times 10^4,\, 7.27 \times 10^{16}]$ for $g_\star^{\mathrm{SM}}$ confirming that 4D truncation would likewise fail there.
- **Formal vs. admissible inferred scales $M_D^{\mathrm{nat}}$ ($\Lambda_{\mathrm{bulk}}/(4\pi) = m_H^{\mathrm{obs}}$, target $\Lambda_{\mathrm{tgt}} = 1573.9\,\mathrm{GeV}$, $g_\star = 1$):** Remember $L < R(M_D) \iff M_D < M_D^{\mathrm{cross}}(L_{\mathrm{PDG}})$. Applying this check at each inferred scale:
  - **$n = 1, 2, 3$:** Regime I is **admissible** ($L_{\mathrm{PDG}}/R = 1.616 \times 10^{-15}$, $4.795 \times 10^{-5}$, and $0.1617$), while Regime IIa ($2.446 \times 10^6$, $3.934 \times 10^5$, $1.333 \times 10^5\,\mathrm{GeV}$) is **formal only** ($L_{\mathrm{PDG}}/R < 1$). Note $n = 3$ lies within a factor of $\sim 6.2$ of $L = R$, where the limiting formulas jump across $M_D^{\mathrm{cross}} = 2.764 \times 10^5\,\mathrm{GeV}$ from $\Lambda_{\mathrm{bulk,I}}/(4\pi) = 273.5\,\mathrm{GeV}$ to $\Lambda_{\mathrm{bulk,IIa}}/(4\pi) = 210.9\,\mathrm{GeV}$ (purely an artifact of matching the asymptotic $L \ll R$ and $L \gg R$ box/torus prefactors).
  - **$n = 4, 5, 6$:** Regime I ($4.635 \times 10^4$, $2.894 \times 10^4$, $2.068 \times 10^4\,\mathrm{GeV}$) is **formal only** ($L_{\mathrm{PDG}}/R = 9.873$, $120.2$, $651.5 > 1$), whereas **Regime IIa is admissible**, yielding **$M_D^{\mathrm{nat,IIa}} = 65.41$, $39.64$, and $27.39\,\mathrm{TeV}$** ($L_{\mathrm{PDG}}/R = 16.55$, $186.8$, $947.3$; $\Lambda_{\mathrm{tgt}} R = 2.337 \times 10^4$, $2.070 \times 10^3$, $408.2 \gg 1$; $\Lambda_{\mathrm{tgt}}/M_D = 0.024, 0.040, 0.057 \ll 1$).
  - At $g_\star = g_\star^{\mathrm{SM}} = 106.75$ (`data/slurm_add_ckn.json`), $n = 1\text{–}2$ are admissible in Regime I ($8.718 \times 10^6$, $8.840 \times 10^5\,\mathrm{GeV}$), $n = 4\text{–}6$ are admissible in Regime IIa ($142.5$, $77.25$, $49.11\,\mathrm{TeV}$), and $n = 3$ straddles the $L=R$ discontinuity (both limiting branches sit on their own side: I at $2.357 \times 10^5\,\mathrm{GeV}$ and IIa at $3.392 \times 10^5\,\mathrm{GeV}$).

### 1.3 Self-consistent Higgs-width fixed points (admissibility checked at each fixed point's own lifetime)

If one eliminates the Higgs width as an external input by solving $m_H^* = F(m_H^*) \equiv \frac{1}{4\pi}\Lambda_{\mathrm{bulk}}^{\mathrm{act}}(n, M_D, \Gamma_H(m_H^*)^{-1})$, each candidate branch solution **must** satisfy the compactification conditions evaluated at **its own lifetime** $L^* = 1/\Gamma_H(m_H^*)$ (and $\Lambda^* = 4\pi m_H^* < M_D$ for EFT validity).

- **Fixed-$\lambda$ (linear $\Gamma_H = c_\Gamma m_H$) branch:** In either Regime I or IIa, $m_H = \kappa c_E M_D (c_\Gamma m_H / M_D)^{2/(n+4)}$ has logarithmic derivative $\gamma_{\mathrm{lin}} = \frac{2}{n+4} < 1$ and formal branch solution
  $$m_H^{*,(\mathrm{I/IIa})} = (\kappa c_{E,\mathrm{I/IIa}})^{\frac{n+4}{n+2}}\, c_\Gamma^{\frac{2}{n+2}}\, M_D, \qquad \frac{d\ln m_H^*}{d\ln M_D} = 1$$
  (verified in SymPy). In Regime IIb (4D), the formal root is $m_H^{*,(\mathrm{IIb})} = (\kappa c_{E,4\mathrm{D}})^2 c_\Gamma M_{\mathrm{Pl}}$ (independent of $M_D$). Applying the compactification conditions at each root's own $L^* = (c_\Gamma m_H^*)^{-1}$ (`data/slurm_add_ckn.json`, $g_\star = 1$):

| $n$ | PDG, $M_D=10^9$: Regime I [GeV] ($L^*/R$) | PDG, $M_D=10^9$: Regime IIa [GeV] ($L^*/R$, $\Lambda^* R$) | Admissible ($M_D=10^9$, PDG) | $b\bar b$, $M_D=10^9$: Admissible [GeV] (reg.) | $b\bar b$, $M_D=M_{\mathrm{Pl}}$: Admissible [GeV] (reg.) |
| ---: | ---: | ---: | :---: | ---: | ---: |
| 0 | $3.097\times 10^{12}$ (4D $M_{\mathrm{Pl}}$) | $3.097\times 10^{12}$ (4D $M_{\mathrm{Pl}}$) | 4D\_IIb | $1.461\times 10^{12}$ (4D\_IIb) | $1.461\times 10^{12}$ (4D\_IIb) |
| 1 | **$6.815\times 10^4$** ($4.78\times 10^{-10}$, A) | $5.122\times 10^4$ ($6.37\times 10^{-10}$, F) | I | $4.129\times 10^4$ (I) | $1.461\times 10^{12}$ (IIb) |
| 2 | **$4.554\times 10^5$** ($0.174$, A\*) | $3.183\times 10^5$ ($0.249$, F) | I\* | $3.128\times 10^5$ (I\*, $L^*/R=0.538$) | $1.461\times 10^{12}$ (IIb) |
| 3 | $1.352\times 10^6$ ($79.0$, F) | **$9.398\times 10^5$** ($113.7$, $3402$, A) | **IIa** | $6.958\times 10^5$ (**IIa**) | $1.461\times 10^{12}$ (IIb) |
| 4 | $2.702\times 10^6$ ($1450$, F) | **$1.915\times 10^6$** ($2046$, $189.0$, A) | **IIa** | $1.491\times 10^6$ (**IIa**) | $1.461\times 10^{12}$ (IIb) |
| 5 | $4.328\times 10^6$ ($7861$, F) | **$3.160\times 10^6$** ($1.08\times 10^4$, $35.9$, A) | **IIa** | $2.549\times 10^6$ (**IIa**) | $1.461\times 10^{12}$ (IIb) |
| 6 | $6.055\times 10^6$ ($2.37\times 10^4$, F) | **$4.573\times 10^6$** ($3.14\times 10^4$, $12.3$, A) | **IIa** | $3.790\times 10^6$ (**IIa**) | $1.461\times 10^{12}$ (IIb) |

  Key corrections from applying compactification conditions at each root's own lifetime:
  - At $M_D = 10^9\,\mathrm{GeV}$ ($c_{\Gamma,\mathrm{PDG}} = 3.250 \times 10^{-5}$), **Regime I is admissible only for $n = 1\text{–}2$** (with $n = 2$ near crossover at $L^*/R = 0.174$; on the $b\bar b$ branch $L^*/R = 0.538$, so finite-size corrections are $\mathcal{O}(1)$). **For $n = 3\text{–}6$, Regime I is formal only ($L^*/R \in [79.0, 2.37 \times 10^4] > 1$) and Regime IIa is the admissible branch** (with $\Lambda^* R \in [12.3, 3402] > 1$; note $n=6$ sits near the order-of-magnitude edge at $\Lambda^* R = 12.31$). For $n = 0$, the hypothetical 4D $M_{\mathrm{Pl}}^{\mathrm{eff}} = 10^9\,\mathrm{GeV}$ formula gives $1.272\,\mathrm{TeV}$, whereas physical 4D $M_{\mathrm{Pl}}$ gives $3.097 \times 10^{12}\,\mathrm{GeV}$. In all admissible $n=1\text{–}6$ solutions at $M_D = 10^9\,\mathrm{GeV}$, $\Lambda^*/M_D \in [8.56 \times 10^{-4},\, 5.75 \times 10^{-2}] \ll 1$.
  - At $M_D = M_{\mathrm{Pl}}$ ($b\bar b$ branch, $c_{\Gamma,b\bar b} = 1.533 \times 10^{-5}$), **both** formal Regime I ($1.01 \times 10^{14}\text{–}1.22 \times 10^{16}\,\mathrm{GeV}$) and formal Regime IIa ($7.56 \times 10^{13}\text{–}9.23 \times 10^{15}\,\mathrm{GeV}$) are **inadmissible** for every $n = 1\text{–}6$ ($L^*/R \sim 10^8\text{–}10^{10} \gg 1$ and $\Lambda^* R \le 0.010 \ll 1$). The **unique admissible fixed point** for all $n = 0\text{–}6$ is the **Regime IIb (4D) solution** $m_H^{*,(\mathrm{IIb})} = 1.461 \times 10^{12}\,\mathrm{GeV}$ ($L^*/R = 6.834 \times 10^{11}$, $\Lambda_{\mathrm{IIa}}(L^*) R \le 1.317 \times 10^{-3}$, **$\Lambda_{4\mathrm{D}}(L^*) R = 1.200 \times 10^{-6} \le 1$**, $\Lambda^*/M_{\mathrm{Pl}} = 7.538 \times 10^{-6}$).
- **Fixed-$v$ ($WW/ZZ$-dominated, cubic $\Gamma_H \propto G_F m_H^3$) branch:** For $m_H \gg 2m_Z$, Regimes I and IIa give $F(m_H) \propto M_D (m_H^3/M_D)^{2/(n+4)}$ with $\gamma_{WW} = \frac{6}{n+4}$ (repulsive for $n=0,1$, marginal for $n=2$, attractive for $n \ge 3$), whereas Regime IIb (4D) gives $\Lambda_{4\mathrm{D}} \propto L^{-1/2} \propto m_H^{3/2}$ with $\gamma_{WW}^{\mathrm{4D}} = \frac{3}{2}$ (repulsive for all $n$). Evaluating the **piecewise admissible** $\Lambda_{\mathrm{bulk}}^{\mathrm{act}}(n, 10^9\,\mathrm{GeV}, \Gamma_H(m_H)^{-1})/(4\pi)$ across $m_H \in [165, 10^{12}]\,\mathrm{GeV}$ (`data/slurm_add_ckn.json`) encounters **`crossover_unresolved` nowhere** (`ww_saw_crossover_unresolved = false` for all $n = 0, \dots, 6$) and yields **no fixed point** for any $n = 0, \dots, 6$ (minimum $\ln(F/m_H) \ge 0.60$ at $n=6$, $\ge 1.74$ at $n=5$, $\ge 3.15$ at $n=4$, $\ge 13.74$ at $n=0$). Furthermore, $\Gamma_H(m_H) = m_H$ occurs already at $m_H = 1440.0\,\mathrm{GeV}$, above which the narrow-width/perturbative Higgs-width description itself breaks down.

---

## Theorem 2: Heavy-Sector 1-Loop Thresholds and Blinov–Draper Depleted DOS

Consider a real singlet scalar $S$ of mass $M_S$ coupled to the Higgs doublet via $\mathcal{L} \supset -\frac{1}{2}\kappa_S S^2 H^\dagger H$.

### 2.1 4D spherical hard cutoff vs. SM Veltman coefficient

With a 4D Euclidean momentum shell $k_E \in [\mu_{\mathrm{IR}}, \Lambda]$, the exact 1-loop additive shift is (verified in SymPy):

$$\Delta m_H^2 = \frac{\kappa_S}{32\pi^2} \int_{\mu_{\mathrm{IR}}^2}^{\Lambda^2} \frac{k^2\,dk^2}{k^2 + M_S^2} = \frac{\kappa_S}{32\pi^2}\left[(\Lambda^2 - \mu_{\mathrm{IR}}^2) - M_S^2 \ln\frac{\Lambda^2 + M_S^2}{\mu_{\mathrm{IR}}^2 + M_S^2}\right].$$

(For a complex scalar, the prefactor doubles to $\kappa_S/(16\pi^2)$.) In the heavy-mass limit $M_S \gg \Lambda$ with $\mu_{\mathrm{IR}} = 0$, SymPy series expansion confirms $\Delta m_H^2 = \frac{\kappa_S \Lambda^4}{64\pi^2 M_S^2} + \mathcal{O}(\Lambda^6/M_S^4)$. Thus requiring $|\Delta m_H^2|/\kappa_S \le v^2$ at the 4D Higgs-diamond cutoff $\Lambda = \sqrt{M_{\mathrm{Pl}}\Gamma_H^{\mathrm{PDG}}} = 9.955867 \times 10^7\,\mathrm{GeV}$ demands $M_S \gtrsim \Lambda^2/(8\pi v) = 1.60 \times 10^{12}\,\mathrm{GeV}$ — and if the heavy sector instead uses its own causal diamond $\Lambda_{\mathrm{self}} = \sqrt{M_{\mathrm{Pl}} M_S}$, then $\Delta m_H^2/\kappa_S$ grows monotonically as $\propto M_{\mathrm{Pl}} M_S$ (`data/slurm_threshold_dos.json`).

In our C++17 implementation (`uvir_ew.cpp`), `hard_cutoff_4d` uses the cancel-free form $b(u - \ln(1+u)) + \mu_{\mathrm{IR}}^2\ln(1+u)$ with $a = \Lambda^2 - \mu_{\mathrm{IR}}^2$, $b = \mu_{\mathrm{IR}}^2 + M_S^2$, $u = a/b$ so that even at $M_S = 10^{18}\,\mathrm{GeV}$ it reproduces the asymptotic value `1.5553802354767041e-07` to full double precision.

For the SM itself (`arXiv:2205.05708v1`, Eq. (21), p. 18), $\Delta m_H^2 = \frac{\Lambda^2}{16\pi^2}\left(-6 y_t^2 + \frac{9}{4}g^2 + \frac{3}{4}g'^2 + 6\lambda_H\right)$. At illustrative $\overline{\mathrm{MS}}(m_t)$ couplings $(y_t, g, g', \lambda_H) = (0.935, 0.648, 0.358, 0.126)$, the bracket evaluates to **`-3.448443`**.

### 2.2 Blinov–Draper depleted-DOS integral: spatial-momentum assumption vs. single-particle energy weight

In `arXiv:2107.03530v1` (Eq. (33), p. 13), the modified relativistic density of states is defined as a function of the **single-particle energy** $\epsilon = \sqrt{k^2 + M_S^2}$: $g(\epsilon) = \epsilon^2 L_{\mathrm{eff}}(\epsilon)^3$ with $L_{\mathrm{eff}}(\epsilon) = \min\!\left(L, M_{\mathrm{Pl}}^{-1}(M_{\mathrm{Pl}}/\epsilon)^n\right)$ and transition scale $\hat\epsilon = M_{\mathrm{Pl}}/(M_{\mathrm{Pl}} L)^{1/n}$ (note $M_{\mathrm{Pl}} \equiv M_p$ in their notation, ignoring $\mathcal{O}(1)$ factors and imposing a QFT UV cutoff $\epsilon \le M_{\mathrm{Pl}}$).

**Explicit extra-assumption disclosure (rev-2):** When applying this prescription to a **massive** singlet $S$ inside the 1-loop Higgs self-energy $\Delta m_H^2 = \frac{\kappa_S}{2}\int \frac{d\omega_E}{2\pi}\int \frac{d^3 k}{(2\pi)^3}\,w\,\frac{1}{\omega_E^2 + k^2 + M_S^2}$, **both** (a) evaluating the depletion weight $w = \min(1, (\hat\epsilon/k)^{3n})$ on the **spatial momentum** $k$ rather than on the single-particle energy $\epsilon = \sqrt{k^2 + M_S^2}$, and (b) leaving the Euclidean frequency $\omega_E \in (-\infty, \infty)$ **unrestricted** (no 4D Lorentz-invariant UV cutoff or local UV counterterm matching) are **extra assumptions beyond `arXiv:2107.03530v1` Eq. (33)**.

#### (A) Spatial-momentum-weighted regulated loop (restricted strictly to that loop)

Weighting $k^2\,dk$ by $\min(1, (\hat\epsilon/k)^{3n})$ and integrating over unrestricted $\omega_E \in (-\infty, \infty)$ gives $\Delta m_H^2 = \frac{\kappa_S \hat\epsilon^2}{8\pi^2} J(x; n)$ with $x = M_S/\hat\epsilon$:

$$J(x; n) = \int_0^1 \frac{u^2\,du}{\sqrt{u^2 + x^2}} + \int_1^{M_{\mathrm{Pl}}/\hat\epsilon} \frac{u^{2-3n}\,du}{\sqrt{u^2 + x^2}}.$$

Strictly within this spatial-momentum-weighted, unrestricted-$\omega_E$ regulated loop:
1. **Massless limit ($x \to 0$, $M_{\mathrm{Pl}}/\hat\epsilon \to \infty$, $n > 2/3$):**
   $$J(0; n) = \frac{1}{2} + \frac{1}{3n - 2} = \frac{3n}{2(3n-2)},$$
   yielding $J(0; 2) = 3/4$ and $\Delta m_H^2/\kappa_S = \frac{3}{32\pi^2}\hat\epsilon^2 = 9.415203 \times 10^{13}\,\mathrm{GeV}^2$ at $\hat\epsilon = 9.955867 \times 10^7\,\mathrm{GeV}$. (Factor-of-2 difference from the 4D spherical cutoff arises from $\int_0^\Lambda \frac{k^2\,dk}{4\pi^2 k} = \frac{\Lambda^2}{8\pi^2}$ vs. $\frac{\Lambda^2}{16\pi^2}$.)
2. **Exact closed form at $n = 2$, $M_{\mathrm{Pl}}/\hat\epsilon \to \infty$:** Verified by SymPy differentiation of both antiderivatives:
   $$J(x; 2) = \frac{1}{2}\left(\sqrt{1+x^2} - x^2 \operatorname{arsinh}\frac{1}{x}\right) + \frac{\sqrt{1+x^2}(x^2 - 2) + 2}{3 x^4}.$$
3. **Heavy-mass limit ($x \gg 1$, $n > 1$):**
   $$J(x; n) \sim \frac{1}{x}\left(\frac{1}{3} + \frac{1}{3n - 3}\right) = \frac{n}{3(n-1)x} \implies \Delta m_H^2 \sim \frac{n \kappa_S}{24\pi^2(n-1)}\,\frac{\hat\epsilon^3}{M_S}.$$
   The $1/M_S$ law and resulting bound
   $$M_S \gtrsim \frac{2}{24\pi^2}\,\frac{\hat\epsilon^3}{v^2} = 1.374393 \times 10^{17}\,\mathrm{GeV}$$
   (at $n = 2$, requiring $\Delta m_H^2/\kappa_S \le v^2$) apply **solely** to this spatial-momentum-weighted regulated loop with unrestricted $\omega_E$ (where modes with $k \lesssim \hat\epsilon$ remain undepleted even when $M_S \gg \hat\epsilon$).

#### (B) Single-particle energy-weighted massive integral ($\epsilon = \sqrt{k^2 + M_S^2}$, $1/M_S^4$ scaling)

If instead we apply the depletion factor directly to the **single-particle energy** $\epsilon = \sqrt{k^2 + M_S^2}$ — i.e., $w(\epsilon) = \min(1, (\hat\epsilon/\epsilon)^{3n})$ with UV cutoff $\epsilon \le M_{\mathrm{Pl}}$ (still retaining unrestricted $\omega_E$ and omitting 4D Lorentz-invariant UV counterterm matching, so this remains a regulated-loop comparison rather than a full UV matching derivation) — the dimensionless integral becomes:

$$J_\epsilon(x; n) = \int_0^{\sqrt{(M_{\mathrm{Pl}}/\hat\epsilon)^2 - x^2}} \frac{u^2\,du}{\sqrt{u^2 + x^2}}\,\min\!\left(1, (u^2 + x^2)^{-3n/2}\right).$$

For every $M_S \ge \hat\epsilon$ ($x \ge 1$), **all** momenta satisfy $\epsilon \ge M_S \ge \hat\epsilon$, so the depletion weight applies across the entire integral. Substituting $u = x t$ in the regime $\hat\epsilon \le M_S \ll M_{\mathrm{Pl}}$ yields:

$$J_\epsilon(x; n) \simeq x^{2-3n}\int_0^\infty \frac{t^2\,dt}{(1 + t^2)^{(3n+1)/2}} = \frac{1}{2}\,B\!\left(\frac{3}{2}, \frac{3n-2}{2}\right) x^{2-3n}.$$

At $n = 2$, SymPy confirms $\int_0^\infty \frac{t^2}{(1+t^2)^{7/2}}\,dt = \frac{2}{15}$, so the heavy-mass power changes from $1/M_S$ to **$1/M_S^4$**:

$$J_\epsilon(x; 2) \simeq \frac{2}{15 x^4} \implies \frac{\Delta m_H^2}{\kappa_S} \simeq \frac{1}{60\pi^2}\,\frac{\hat\epsilon^6}{M_S^4} \qquad (\hat\epsilon \le M_S \ll M_{\mathrm{Pl}}).$$

Requiring $\Delta m_H^2/\kappa_S \le v^2$ then yields:

$$M_S \gtrsim \left(\frac{\hat\epsilon^6}{60\pi^2 v^2}\right)^{1/4} = 1.283348 \times 10^{10}\,\mathrm{GeV}$$

($x_{\mathrm{thr}} = M_S/\hat\epsilon = 128.90$, $M_S/M_{\mathrm{Pl}} = 5.270 \times 10^{-9}$, **well below** both the Planck scale and the $1.60 \times 10^{12}\,\mathrm{GeV}$ 4D hard-cutoff estimate). Numerical checks in `data/slurm_threshold_dos.json` (`dos_energy_weighted_n2`) confirm `J_eps = 0.74999995` at $x = 10^{-4}$ (approaching $J(0; 2) = 3/4$), `0.73169270` at $x = 0.1$, `0.133333333333333` $= 2/15$ at $x = 1$, and `ratio_to_asymp = 0.999999999999998` at $x = 10, 100, 10^4$ (`0.999999999476` at $x = 10^8$, finite-$M_{\mathrm{Pl}}$ ratio $10^{11}$).

Numerical quadrature in `data/slurm_threshold_dos.json` matches the cancel-free closed form $J(x; 2)$ (using binomial series for $x < 0.25$ in `part2` and $x > 5$ in `part1`), the energy-weighted $J_\epsilon(x; 2)$ values, and 80-dps `mpmath.quad` across all tested $n \in \{1.2, 4/3, 1.5, 2, 3\}$ and $x \in [10^{-4}, 10^4]$ (`thm2_max_rel_err = 2.500e-15`).

---

## Theorem 3: Gauged $P(X)$ Higgs Classicalizer Audit, `Ein` Counterexample, and $\mathcal{K}(\zeta, X)$ Identity

We audit `arXiv:2611.30764v1` (Berteaux & Nortier, 23 Nov 2026; note printed page $= \text{PDF page} - 1$ because of the arXiv cover page).

### 3.1 Exact SymPy verification and two mathematical errata

In signature $(+,-,-,-)$ with unitary gauge $\phi = \rho/\sqrt{2}$, $\zeta = \phi^*\phi/\Lambda_A^2 = \rho^2/(2\Lambda_A^2)$, $X = (D_\mu\phi)^*(D^\mu\phi)/\Lambda_\ast^4$, and $P_2(X) = X - X^2$:

1. **Printed Eqs. (B.1)–(B.7) (pp. 20–21, PDF pp. 21–22):** All powers $g^0, \dots, g^4$ of $\Lambda_\ast^4(X - X^2)$ and the unitary-gauge expansion around $\bar\rho(r)$ match SymPy identically, including the nonlinear scaling substitution $\bar\rho' = \sqrt{Z}\Lambda_\ast^2$, $\bar\rho = 3r_0\sqrt{Z}\Lambda_\ast^2$, $\delta\rho = \delta\rho_Z/\sqrt{Z}$ ($\Lambda_B = \sqrt{Z}\Lambda_\ast$) up to the explicitly subleading $1$ relative to $Z$ terms. (Manual typo: Eq. (B.6) on printed p. 20 has a mismatched `\left[ ... \right\}` brace.)
2. **ERRATUM 1 — Printed Eq. (B.10) (p. 21, PDF p. 22):** From Eq. (B.9), $-\frac{g^4}{4\Lambda_\ast^4}(\bar\rho + \delta\rho)^4 A^4$, the coefficient of $\delta\rho_Z^4 (A^2)^2$ after $\delta\rho = \delta\rho_Z/\sqrt{Z}$ is $-\frac{g^4}{4\Lambda_B^4}$. Printed Eq. (B.10) writes $+\delta\rho_Z^4/\Lambda_B^4$ (overall sign factored out), **missing the factor of $1/4$** (`printed/exact = 4`, difference $+\frac{3}{4}g^4\delta\rho_Z^4(A^2)^2/\Lambda_B^4$).
3. **Printed Eqs. (3.37)–(3.38) and Eqs. (B.11)–(B.12) (pp. 16, 21–22):** Expanding $-\frac{1}{4}G_{\mu\nu}G^{\mu\nu}$ with $G_{\mu\nu} = F_{\mu\nu} - \frac{1}{2}(\partial_\mu a\,A_\nu - \partial_\nu a\,A_\mu)$ using explicit $4\times 4$ tensor components produces all **23 terms** of printed Eq. (B.11) and Eq. (B.12) identically (`23/23` exact in SymPy).
4. **ERRATUM 2 — Printed Eq. (3.39) (p. 16, PDF p. 17):** Because $g(\phi) = g_0 e^{-a(\zeta)/2}$ gives $g^2/g_0^2 = e^{-a(\zeta)}$ and $\zeta = \bar\rho^2/(2\Lambda_A^2)$, at $\Lambda_A = \Lambda_\ast$ and $\bar\rho = 3r_0\sqrt{Z}\Lambda_\ast^2$ the exact exponent is $-\frac{1}{2}Z(3r_0/\ell_\ast)^2$. Printed Eq. (3.39) writes $e^{-Z(3r_0/\ell_\ast)^2}$, **missing the factor of $1/2$ in the exponent** (`printed/exact = 2`).
5. **Radial sound speed derived from printed Eq. (3.17) (p. 11):** Eq. (3.17) prints $\mathcal{L}_{\mathrm{kin1}}$, from which we *derive* $c_{s,r}^2 = (1 + 3u^2)/(1 + u^2)$ (not printed directly in Eq. (3.17)), verifying superluminal radial propagation $1 < c_{s,r}^2 \le 3$ inside the Vainshtein core ($u > 0$).
6. **Schrödinger potential:** Direct spherical Laplacian gives $e^{-a/2}\nabla^2(e^{a/2}) = \frac{1}{2}a'' + \frac{1}{4}a'^2 + \frac{1}{r}a'$ identically.

### 3.2 Omitted integration constant $c_0$, source sign vs. boundary condition, and zero-crossings

In `arXiv:2611.30764v1`, Eqs. (2.5) and (3.27) fix the probe source to $\mathcal{E} > 0$, so the static cubic radial equation $u(x) + u(x)^3 = x^{-2}$ ($x = r/R_V$) fixes **only the derivative**:

$$\bar\rho'(r) = +u(x)\Lambda_\ast^2 > 0 \qquad (\mathcal{E} > 0,\;\text{exact sign of arXiv:2611.30764v1}).$$

The additive integration constant $\bar\rho(r_0) = \bar\rho(0) + \int_0^{r_0}\bar\rho'(r)\,dr$ (or $\bar\rho(\infty) - \int_{r_0}^\infty\bar\rho'(r)\,dr$) is **not** fixed by the radial equation — it is an **assumed boundary condition**:
1. **Assumed core boundary condition $\bar\rho(0) = 0$ (used implicitly on printed pp. 21–22):** Writing $\bar\rho(r_0) \simeq (3r_0/\ell_\ast)\Lambda_B(r_0)$ imposes $\bar\rho(0) = 0$. Integrating outward from $r = 0$ with $\mathcal{E} > 0$ ($\bar\rho' > 0$) gives a strictly positive regular core patch $\bar\rho(x) = R_V\Lambda_\ast^2 [c_0 - I(x)] > 0$ for all $x > 0$, where $I(x) = \int_x^\infty u(x')\,dx'$ and $c_0 = I(0)$. However, this **forces the asymptotic value** to $\bar\rho(\infty) = c_0 R_V\Lambda_\ast^2 \gg v$ (at $E/\Lambda_\ast = 10^8$, $R_V\Lambda_\ast = 2820.95$ and $\bar\rho(\infty)/\Lambda_\ast = c_0 R_V\Lambda_\ast = 10460.5$, **not** the electroweak vacuum $v$).
2. **Assumed electroweak vacuum boundary condition $\bar\rho(\infty) = v$ with $\mathcal{E} > 0$ ($\bar\rho' > 0$):** Integrating inward gives $\bar\rho(x) = v - R_V\Lambda_\ast^2 I(x)$, which **necessarily crosses zero** at $I(x_0) = v/(R_V\Lambda_\ast^2)$ (at $x_0 = 0.87117404$ for $1$, $9.99980002$ for $10^{-1}$, $100.000000$ for $10^{-2}$, $1000.000000$ for $10^{-3}$, and $1.000000\times 10^6$ for $10^{-6}$, matching $I(x) \sim 1/x$ asymptotically). Note that obtaining a strictly positive $\bar\rho(x) = v + R_V\Lambda_\ast^2 I(x)$ together with $\bar\rho(\infty) = v$ requires reversing the source sign to **$\mathcal{E} < 0$** ($\bar\rho'(r) = -u(x)\Lambda_\ast^2 < 0$).

Using the substitution $u = t^2$ on $[0,1]$ and $u = 1/t^2$ on $[1,\infty)$, the exact finite core integral is:

$$c_0 \equiv I(0) = \int_0^\infty \frac{du}{\sqrt{u + u^3}} = 4\int_0^1 \frac{dt}{\sqrt{1+t^4}} = \frac{1}{2}B\!\left(\tfrac{1}{4}, \tfrac{1}{4}\right) = \frac{\Gamma(1/4)^2}{2\sqrt{\pi}} = 3.70814935460274383687\ldots$$

Our 80-dps `mpmath.iv` enclosure has width `2.530e-80` and agrees with C++17 Gauss–Legendre quadrature (`3.7081493546027358`, rel. err `2.16e-15`).

### 3.3 Entire strictly increasing counterexample: $a_p(\zeta) = p\,\mathrm{Ein}(\zeta)$

Printed p. 16 (above Eq. (3.38)) states: *"In what follows, we take $a(\zeta)=\zeta$, since the results generalize to any increasing entire function."* We refute this universality claim by constructing the explicit family

$$a_p(\zeta) = p\,\mathrm{Ein}(\zeta) = p \int_0^\zeta \frac{1 - e^{-t}}{t}\,dt = p\sum_{k=1}^\infty \frac{(-1)^{k-1}\zeta^k}{k\cdot k!} \qquad (p > 1).$$

Every $a_p$ is **entire** (infinite radius of convergence) and **strictly increasing** ($a_p'(\zeta) = p(1-e^{-\zeta})/\zeta > 0$ for all $\zeta > 0$). As $\zeta \to \infty$, $\mathrm{Ein}(\zeta) = \gamma_E + \ln\zeta + E_1(\zeta)$, so $g(\bar\rho) = g_0 e^{-a_p/2} \sim \bar\rho^{-p}$. Consequently:
- Covariant vector mass ratio: $M_{A,\mathrm{cov}}^{\mathrm{eff}}/\Lambda_B \propto \bar\rho^{1-p} \to 0$ for $p > 1$.
- Quartic vector-Higgs vertex: $g^4\bar\rho^4 \propto \bar\rho^{4-4p} \to 0$ for $p > 1$.
- Derivative-mixing mass ratio: $M_{\mathrm{imp}}/\Lambda_B = p\frac{\Lambda_\ast}{\Lambda_A}\frac{1-e^{-\zeta}}{\sqrt{2\zeta}} \cdot \frac{u}{\sqrt{1+u^2}}$ is **globally bounded** because $(1-e^{-\zeta})/\sqrt{2\zeta}$ attains its unique maximum at $(1+2\zeta_\ast)e^{-\zeta_\ast} = 1$, i.e.,
  $$\zeta_\ast = -W_{-1}\!\left(-\tfrac{1}{2\sqrt{e}}\right) - \tfrac{1}{2} = 1.2564312086\ldots, \qquad \max_{\zeta>0}\frac{1-e^{-\zeta}}{\sqrt{2\zeta}} = 0.45125623\ldots$$
  (`mpmath.iv` enclosure width `7.183e-71` from certified sign-change bracket on $[\zeta_\ast - 10^{-70}, \zeta_\ast + 10^{-70}]$).

**(A) Exact source sign of `arXiv:2611.30764v1` Eqs. (2.5) and (3.27) ($\mathcal{E} > 0$, $\bar\rho' > 0$, assumed $\bar\rho(0) = 0 \implies \bar\rho(\infty) = 10460.5\,\Lambda_\ast \gg v$):** Regular core patch at $E/\Lambda_\ast = 10^8$, $g_0 = 0.3$, $\Lambda_A = 2\Lambda_\ast$ (`chameleon_profiles_correct_source` in `data/slurm_classicalizer.json`, evaluated via cancel-free $J_0(x) = \int_0^x u(x')\,dx'$):

| $x = r/R_V$ | $u$ | $\bar\rho/\Lambda_\ast$ | $\bar\zeta$ | $M_{\mathrm{imp}}^{\mathrm{lin}}/\Lambda_B$ | $M_{A,\mathrm{cov}}^{\mathrm{Ein}_2}/\Lambda_B$ | $M_{\mathrm{imp}}^{\mathrm{Ein}_2}/\Lambda_B$ | $\frac{1}{4}g^4\bar\rho^4/\Lambda_\ast^4$ ($\mathrm{Ein}_2$) | $V_{\mathrm{eff}}/\Lambda_B^2$ ($\mathrm{Ein}_2$) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $10^{-10}$ | $4.642\times 10^6$ | $3.928$ | $1.929$ | $0.4910$ | $7.002\times 10^{-8}$ | $0.4352$ | $2.790\times 10^{-3}$ | $+0.5944$ |
| $10^{-8}$ | $2.154\times 10^5$ | $18.23$ | $41.55$ | $2.279$ | $3.430\times 10^{-7}$ | $0.1097$ | $7.459\times 10^{-6}$ | $+0.03008$ |
| $10^{-5}$ | $2154.4$ | $182.3$ | $4155.4$ | **$22.79$** | $3.430\times 10^{-6}$ | $1.097\times 10^{-2}$ | $7.459\times 10^{-10}$ | $+3.008\times 10^{-4}$ |
| $10^{-3}$ | $100.00$ | $846.3$ | $8.952\times 10^4$ | **$105.8$** | $1.592\times 10^{-5}$ | $2.363\times 10^{-3}$ | $1.607\times 10^{-12}$ | $+1.396\times 10^{-5}$ |
| $0.01$ | $21.53$ | $1823.0$ | $4.154\times 10^5$ | **$227.6$** | $3.430\times 10^{-5}$ | $1.096\times 10^{-3}$ | $7.463\times 10^{-14}$ | $+3.002\times 10^{-6}$ |
| $0.1$ | $4.570$ | $3915.9$ | $1.917\times 10^6$ | **$478.2$** | $7.356\times 10^{-5}$ | $4.989\times 10^{-4}$ | $3.505\times 10^{-15}$ | $+6.207\times 10^{-7}$ |
| $0.5$ | $1.379$ | $6539.7$ | $5.346\times 10^6$ | **$661.7$** | $1.210\times 10^{-4}$ | $2.476\times 10^{-4}$ | $4.506\times 10^{-16}$ | $+1.475\times 10^{-7}$ |
| $1.0$ | $0.682$ | $7908.5$ | $7.818\times 10^6$ | **$557.2$** | $1.407\times 10^{-4}$ | $1.425\times 10^{-4}$ | $2.107\times 10^{-16}$ | $+4.259\times 10^{-8}$ |
| $5.0$ | $0.040$ | $9896.5$ | $1.224\times 10^7$ | **$49.36$** | $1.361\times 10^{-4}$ | $8.064\times 10^{-6}$ | $8.593\times 10^{-17}$ | $+3.614\times 10^{-11}$ |

On this exact-source-sign core patch ($\bar\rho' > 0$), all three tested background-controlled ratios remain strictly suppressed across $x \in [10^{-5}, 0.5]$ (`mcov <= 1.210e-4`, `mimp <= 1.097e-2`, `quart4 <= 7.459e-10`; even down to $x = 10^{-10}$, `mimp = 0.4352` stays below the certified global ceiling $2\cdot(1/2)\cdot 0.45125623 = 0.4513$), while the linear choice $a = \zeta$ hits $M_{\mathrm{imp}}^{\mathrm{lin}}/\Lambda_B = 661.7$ at $x = 0.5$ (`22.79` at $x = 10^{-5}$).

**(B) Reversed-source example ($\mathcal{E} < 0$, $\bar\rho' < 0$, assumed $\bar\rho(\infty) = v = 0.246\,\Lambda_\ast$):** Relabeled explicitly as `source_sign: reversed_E_lt_0_rhop_lt_0`, `boundary_condition: assumed_rho_inf_eq_v` (`chameleon_profiles` in `data/slurm_classicalizer.json`), included for comparison at $E/\Lambda_\ast = 10^8$, $g_0 = 0.3$, $\Lambda_A = 2\Lambda_\ast$:

| $x = r/R_V$ | $u$ | $\bar\rho/\Lambda_\ast$ | $M_{\mathrm{imp}}^{\mathrm{lin}}/\Lambda_B$ | $M_{A,\mathrm{cov}}^{\mathrm{Ein}_2}/\Lambda_B$ | $M_{\mathrm{imp}}^{\mathrm{Ein}_2}/\Lambda_B$ | $\frac{1}{4}g^4\bar\rho^4/\Lambda_\ast^4$ ($\mathrm{Ein}_2$) | $V_{\mathrm{eff}}/\Lambda_B^2$ ($\mathrm{Ein}_2$) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $10^{-5}$ | $2154.4$ | $10278.4$ | **$1284.8$** | $6.085\times 10^{-8}$ | $1.946\times 10^{-4}$ | $7.385\times 10^{-17}$ | $-4.250\times 10^{-6}$ |
| $10^{-3}$ | $100.00$ | $9614.5$ | **$1201.7$** | $1.402\times 10^{-6}$ | $2.080\times 10^{-4}$ | $9.646\times 10^{-17}$ | $-9.615\times 10^{-7}$ |
| $10^{-1}$ | $4.570$ | $6544.8$ | **$799.2$** | $4.401\times 10^{-5}$ | $2.985\times 10^{-4}$ | $4.492\times 10^{-16}$ | $-2.523\times 10^{-7}$ |
| $0.5$ | $1.379$ | $3921.0$ | **$396.8$** | $2.018\times 10^{-4}$ | $4.129\times 10^{-4}$ | $3.487\times 10^{-15}$ | $-1.097\times 10^{-7}$ |
| $1.0$ | $0.682$ | $2552.3$ | **$179.8$** | $4.361\times 10^{-4}$ | $4.417\times 10^{-4}$ | $1.942\times 10^{-14}$ | $-2.956\times 10^{-9}$ |
| $5.0$ | $0.040$ | $564.3$ | **$2.815$** | $2.386\times 10^{-3}$ | $1.414\times 10^{-4}$ | $8.131\times 10^{-12}$ | $+9.939\times 10^{-9}$ |

(A non-entire polynomial gauge kinetic function $f_p(\zeta) = (1+c_p\zeta)^p$ gives the same asymptotic suppression; see `mcov_poly2`, `mimp_poly2` in `data/slurm_classicalizer.json`.)

**Explicit scope and physics caveats on the counterexample:**
1. **Scope restriction (tested operators, source signs, and boundary conditions):** The numerical checks above test **only** the three background-controlled ratios $M_{A,\mathrm{cov}}^{\mathrm{eff}}/\Lambda_B$, $M_{\mathrm{imp}}/\Lambda_B$, and $\frac{1}{4}g^4\bar\rho^4/\Lambda_\ast^4$ (plus the quadratic Schrödinger potential diagnostic $V_{\mathrm{eff}}/\Lambda_B^2$) at $p = 2$, $E/\Lambda_\ast = 10^8$, $g_0 = 0.3$, $\Lambda_A = 2\Lambda_\ast$, on (A) the exact-source-sign ($\mathcal{E} > 0$, $\bar\rho' > 0$) core patch with assumed $\bar\rho(0) = 0$ (which implies $\bar\rho(\infty) = c_0 R_V\Lambda_\ast^2 \gg v$, matching the implicit BC of `arXiv:2611.30764v1` pp. 21–22 rather than the EW vacuum BC) and (B) the reversed-source ($\mathcal{E} < 0$, $\bar\rho' < 0$) example with assumed $\bar\rho(\infty) = v$. We do **not** claim suppression of the full 23-term fluctuation vertex set of Eqs. (B.11)–(B.12) (nor of additional $a_p^{(k)}(\bar\zeta)$ vertices generated when nonlinear $a_p(\zeta)$ is expanded in $\delta\rho$, nor of the $g(\bar\rho)^2$-weighted $\delta\rho_Z$ terms in Eq. (B.7)), and we do **not** test the zero-crossing branch ($\mathcal{E} > 0$ with assumed $\bar\rho(\infty) = v$, where $\bar\rho(x_0) = 0$, $a_p(0) = 0$, and $g(\bar\rho) = g_0$ unsuppressed). Moreover, the global bound $M_{\mathrm{imp}}/\Lambda_B \le p(\Lambda_\ast/\Lambda_A)\cdot 0.45125623\ldots$ stays below unity only for $\Lambda_A \gtrsim 0.451\,p\,\Lambda_\ast$ (satisfied at $p=2, \Lambda_A = 2\Lambda_\ast$).
2. **Physics caveats:** While $a_p(\zeta) = p\,\mathrm{Ein}(\zeta)$ refutes the broad universality phrasing on printed p. 16 for the three tested ratios on both the exact-source-sign ($\mathcal{E} > 0, \bar\rho' > 0$, assumed $\bar\rho(0)=0$) core patch and the reversed-source ($\mathcal{E} < 0, \bar\rho' < 0$, assumed $\bar\rho(\infty)=v$) example, it does **not** rescue Higgs classicalization as a viable electroweak model because: (i) expanding $e^{-a_p(\zeta)}$ around the electroweak vacuum induces a dimension-6 operator $\propto (H^\dagger H) F_{\mu\nu}F^{\mu\nu}/\Lambda_A^2$ constrained by Higgs-to-$\gamma\gamma$ / EW precision data unless $\Lambda_A \gg v$; (ii) deep inside the core $g(\bar\rho) \to 0$ screens the gauge charge dielectrically; and (iii) it provides **no mechanism to stabilize $m_H^2$** against heavy threshold corrections.

### 3.4 Generalized $\mathcal{K}(\zeta, X)$: formal $\mathcal{K}_X$ ratio, withdrawn shell bound, and normalized operator scales

For $\mathcal{L} = -\frac{1}{4}F_{\mu\nu}F^{\mu\nu} + \Lambda_\ast^4 \mathcal{K}(\zeta, X)$ (Eq. (4.1), printed p. 18) with $a = 0$, expanding around a static radial profile $\bar\rho(r)$ ($\bar X = -w^2/2$ with $w = -\bar\rho'/\Lambda_\ast^2$, $\bar\zeta = \bar\rho^2/(2\Lambda_A^2)$) gives anisotropic scalar kinetic normalizations $Z_\perp = \mathcal{K}_X$ and $Z_r = \mathcal{K}_X + 2\bar X\mathcal{K}_{XX}$ ($c_{s,r}^2 = Z_r/Z_\perp$), while the covariant vector mass is $M_{A,\mathrm{cov}}^{\mathrm{eff}} = \sqrt{\mathcal{K}_X}\,g_0\bar\rho$. Defining the formal transverse rescaling $\Lambda_{B,\perp} \equiv \sqrt{\mathcal{K}_X}\,\Lambda_\ast$ yields the algebraic cancellation identity (verified in SymPy):

$$\frac{M_{A,\mathrm{cov}}^{\mathrm{eff}}}{\Lambda_{B,\perp}} = \frac{g_0\bar\rho}{\Lambda_\ast}.$$

**Withdrawal of universal shell bound & revised perturbative-cutoff derivation:** In our initial version, we treated $\Lambda_{B,\perp}$ as the universal perturbative cutoff, inferred a universal shell bound $\Delta r \le 2\ell_\ast/g_0$, and concluded purely from $g_0\bar\rho/\Lambda_\ast > 1$ that all five ODE profiles violate perturbativity. We **withdraw** the universal shell bound $\Delta r \le 2\ell_\ast/g_0$ and that blanket inference: $\Lambda_{B,\perp}$ is **not** the perturbative cutoff of $\mathcal{K}(\zeta, X)$ when $f(\zeta) \ne 1$ or $f'(\zeta) \ne 0$, and for $f(\zeta) \gg 1$ the nonlinear regime $\mathcal{K}_X = 1 + f w^2 \gg 1$ can occur even with $w \ll 1$, so $\bar\rho \le \Lambda_\ast/g_0$ does not imply $\Delta r \le 2\ell_\ast/g_0$.

Instead, specializing to $\mathcal{K}(\zeta, X) = X - f(\zeta) X^2$ at $\Lambda_A = \Lambda_\ast$ (with $\delta\rho_Z = \sqrt{\mathcal{K}_X}\,\delta\rho$, $\mathcal{K}_X = 1 + f w^2$, $Z_r = 1 + 3 f w^2$, and $c_{s,r} = \sqrt{Z_r/\mathcal{K}_X} \in [1, \sqrt{3}]$), we expand $\Lambda_\ast^4\mathcal{K}(\bar\zeta + \delta\zeta, \bar X + \delta X)$ in SymPy through $\delta\rho_Z^4$ and $A^2, A^4$ — including **all** combined $f, f', f'', f''', f''''$ field-dependent vertices (exact radial Euler–Lagrange equation $\frac{d\hat G}{ds} = -\frac{1}{4} f'(\bar\zeta)\tilde\rho(R_V\Lambda_\ast)w^4 x^3$ also verified in SymPy). In units of $\Lambda_\ast$, the key canonically normalized operator suppression scales (tree-level NDA $|c_d|^{-1/(d-4)}$; dropping $\mathcal{O}(1)$ combinatorial/loop factors and anisotropic $c_{s,r}$ factors) are:
- Pure scalar derivative operators: $\Lambda_{\mathrm{der},4} = \sqrt{\mathcal{K}_X}\,f^{-1/4}$ (from $-\frac{f}{4\mathcal{K}_X^2}(\partial\delta\rho_Z)^4$) and $\Lambda_{\mathrm{der},3} = \mathcal{K}_X^{3/4}/\sqrt{f w}$ (from $\frac{f w}{\mathcal{K}_X^{3/2}}(\partial_r\delta\rho_Z)(\partial\delta\rho_Z)^2$). Note $\Lambda_{\mathrm{der},4}$ differs from $\Lambda_{B,\perp}$ by $f^{-1/4}$, so $M_{A,\mathrm{cov}}^{\mathrm{eff}}/\Lambda_{\mathrm{der},4} = f^{1/4} g_0 \tilde\rho$.
- Pure 4-photon dimensionless quartic: $-\lambda_{4A} (A^2)^2$ with $\lambda_{4A} = \frac{1}{4} f g_0^4 \tilde\rho^4$.
- Gauge–Higgs mixing operators: $\Lambda_{\mathrm{mix},6} = \sqrt{2\mathcal{K}_X/(f g_0^2 \tilde\rho^2)}$ from $-\frac{f g_0^2 \tilde\rho^2}{2\mathcal{K}_X}(\partial\delta\rho_Z)^2 A^2$, plus exact combined field-dependent dim-5 operators $\Lambda_{\mathrm{fd},4A} = \left[\frac{1}{4}|4f + f'\tilde\rho^2| g_0^4 \tilde\rho^3 / \sqrt{\mathcal{K}_X}\right]^{-1}$ (from $\delta\rho_Z A^4$) and $\Lambda_{\mathrm{fd},A^2\partial r} = \left[|2f + f'\tilde\rho^2| g_0^2 \tilde\rho w / \mathcal{K}_X\right]^{-1}$ (from $\delta\rho_Z (\partial_r\delta\rho_Z) A^2$), as well as $\delta\rho_Z(\partial\delta\rho_Z)^2$, $\delta\rho_Z(\partial_r\delta\rho_Z)^2$, $\delta\rho_Z^2(\partial\delta\rho_Z)^2$, $\delta\rho_Z A^2$, and the scalar effective mass-squared $m_{\rho,\mathrm{eff}}^2 = (f' + f''\tilde\rho^2)w^4/(4\mathcal{K}_X)$ (excluding IBP of kinetic-mass mixing).

Evaluating these normalized scales at the end of our inward 4000-step RK4 ODEs ($x = 10^{-3}$, benchmark $\Lambda_A = \Lambda_\ast$, $g_0 = 0.3$, $\rho_\infty/\Lambda_\ast = 0.25$, $R_V\Lambda_\ast = 10$; `data/slurm_classicalizer.json`, where `f_exp_zeta_small` reaches `max_zeta = 13.948 < 200`, never hitting the overflow clamp):

| Model $f(\zeta)$ | Blew up? | $\tilde\rho(10^{-3})$ | $w(10^{-3})$ | $M_{A,\mathrm{cov}}^{\mathrm{eff}}/\Lambda_{B,\perp}$ (formal) | $\Lambda_{\mathrm{der},4}$ | $M_{A,\mathrm{cov}}^{\mathrm{eff}}/\Lambda_{\mathrm{der},4}$ | $\Lambda_{\mathrm{mix},6}$ | $\Lambda_{\mathrm{fd},4A}$ | $\lambda_{4A}$ | $m_{\rho,\mathrm{eff}}^2$ | $M_{A,\mathrm{cov}}^{\mathrm{eff}}/\Lambda_{\mathrm{EFT}}^{\mathrm{NDA}}$ |
| --- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $1$ | false | $34.33$ | $100.00$ | $10.30$ | $100.0$ | **$10.30$** | $13.73$ | $0.305$ | $2813$ | $0$ | $3376$ |
| $1 + \zeta$ | false | $14.76$ | $24.22$ | $4.43$ | $78.42$ | **$14.33$** | $7.738$ | $0.0594$ | $1.055\times 10^4$ | $1.335$ | $1.893\times 10^4$ |
| $(1 + \zeta)^2$ | false | $9.181$ | $10.45$ | $2.75$ | $68.62$ | **$18.09$** | $5.364$ | $0.0195$ | $2.678\times 10^4$ | $3.735$ | $6.353\times 10^4$ |
| $e^{\min(\zeta, 200)}$ | false | $5.282$ | $1.904$ | $1.58$ | $62.25$ | **$51.79$** | $1.700$ | $1.87\times 10^{-4}$ | $1.799\times 10^6$ | $26.20$ | $1.722\times 10^7$ |
| $1/(1+\zeta)$ | false | $274.1$ | $2673.8$ | $82.23$ | $192.6$ | **$5.91$** | $46.11$ | $6.230$ | $304.2$ | $142.0$ | $182.5$ |

At this single benchmark point ($x = 10^{-3}$, $g_0 = 0.3$, $\Lambda_A = \Lambda_\ast$, $R_V\Lambda_\ast = 10$, $\rho_\infty/\Lambda_\ast = 0.25$), all five profiles have $M_{A,\mathrm{cov}}^{\mathrm{eff}}/\Lambda_{\mathrm{der},4} \in [5.91, 51.79] > 1$, $\lambda_{4A} \in [304.2, 1.80 \times 10^6] > (4\pi)^2$, and $M_{A,\mathrm{cov}}^{\mathrm{eff}}/\Lambda_{\mathrm{EFT}}^{\mathrm{NDA}} \in [182.5, 1.72 \times 10^7] > 1$ (note also the local background resolution scale is $1/r_0 = 100\,\Lambda_\ast$, and `c_s,r` lies in $[1.729, 1.732]$). This is strictly a **benchmark-point NDA diagnostic** for these five explicit profiles — **not** a universal bound on shell width or a general no-go theorem over arbitrary $\mathcal{K}(\zeta, X)$, smaller $g_0$, or larger $\Lambda_A/\Lambda_\ast$. (Notice, e.g., that $f = 1/(1+\zeta)$ causes exact leading-order cancellation in $2f + f'\tilde\rho^2 = 2/(1+\zeta)^2$, raising $\Lambda_{\mathrm{fd},A^2\partial r}$ to $2.05 \times 10^6\,\Lambda_\ast$, and lowers $\lambda_{4A}$ to $304.2$.)

---

## Theorem 4: WGC Magnetic Cutoff Bounds and Barbieri–Giudice Sensitivities

We analyze the magnetic Weak Gravity Conjecture $\Lambda_{\mathrm{mag}} \lesssim g M_{\mathrm{Pl}}$ (`arXiv:1904.08426v1`, Eq. (1.2), p. 2; `arXiv:1402.2287v2`, Eq. (2), p. 1, written with $q$).

### 4.1 $U(1)_{B-L}$ obstruction and convex-hull condition

If the lightest Dirac neutrino of unit $U(1)_{B-L}$ charge satisfies the electric Weak Gravity Conjecture ($q/m \gtrsim 1/M_{\mathrm{Pl}}$, dropping the $\mathcal{O}(1)$ factor $\sqrt{2}$ as in `arXiv:1904.08426v1` Eq. (1.1), p. 2), then $m_\nu \lesssim g_{B-L} M_{\mathrm{Pl}}$, equivalently $g_{B-L} \gtrsim m_\nu / M_{\mathrm{Pl}}$ (`data/slurm_wgc_bg.json`):
- $g_{\min}(m_\nu = 0.05\,\mathrm{eV}) = 2.053 \times 10^{-29}$, $g_{\min}(m_\nu = 0.10\,\mathrm{eV}) = 4.106 \times 10^{-29}$ (reduced $M_{\mathrm{Pl}}$; $8.191 \times 10^{-30}$ full $M_{\mathrm{Pl}}$; keeping the exact extremal Reissner–Nordström $\sqrt{2}$ lowers $g_{\min}$ by $1/\sqrt{2}$).
- **Conditional magnetic-cutoff estimate:** *Assuming* (i) an **unbroken, long-range** $U(1)_{B-L}$ force (so the Eöt-Wash fifth-force bound $g_{B-L} \lesssim 10^{-24}$ from `arXiv:1402.2287v2`, p. 4 applies, whereas a Higgsed/massive $U(1)_{B-L}$ evades both the long-range force bound and the WGC argument, as noted in `arXiv:1402.2287v2` Sec. III(i)) and (ii) the **conjectured magnetic WGC cutoff** $\Lambda_{\mathrm{mag}} \lesssim g_{B-L} M_{\mathrm{Pl}}$ (which need not terminate all 4D QFT if, e.g., $U(1)_{B-L}$ embeds in a Higgsed non-Abelian group such as $SU(2)_{B-L}$, `arXiv:1904.08426v1` Sec. 1), we obtain $\Lambda_{\mathrm{mag}} \lesssim 10^{-24} M_{\mathrm{Pl}} = 2.435 \times 10^{-6}\,\mathrm{GeV}$ ($\simeq 2.4\,\mathrm{keV}$, reduced $M_{\mathrm{Pl}}$; $1.221 \times 10^{-5}\,\mathrm{GeV} \simeq 12.2\,\mathrm{keV}$, full $M_{\mathrm{Pl}}$).
- For the two-species convex-hull inequality (`arXiv:1402.2287v2`, Eq. (9), p. 3), $(\vec z_1^2 - 1)(\vec z_2^2 - 1) > (1 + |\vec z_1\cdot\vec z_2|)^2$, two orthogonal equal-ratio states ($\vec z_1\cdot\vec z_2 = 0$, $|\vec z_1| = |\vec z_2| = z$) require $z > \sqrt{2}$ (verified in SymPy).

### 4.2 Scalar and fermionic WGC models: Euler sum rules and optimal tuning

1. **Scalar model (`arXiv:1904.08426v1`, Eqs. (2.4)–(2.9), pp. 9–10):** $v^2 = 2(m_\Phi^2 - m^2)/\kappa$ yields exact Barbieri–Giudice sum rule $\Delta_{m_\Phi^2} + \Delta_{m^2} = 1$ (verified in SymPy).
2. **Fermionic model (`arXiv:1904.08426v1`, Eqs. (2.13)–(2.18), pp. 11–12):** With mass matrix $M_\pi = \begin{pmatrix} m_L & yv/\sqrt{2} \\ -yv/\sqrt{2} & m_N \end{pmatrix}$ at phase $\phi = \pi$ (whereas $\phi = 0$ hits $\det M_0 = 0$ at $y^2 v^2 = 2 m_L m_N$), the characteristic equation factorizes exactly (verified in SymPy):
   $$v^2 = \frac{2(m_{\chi_1} - m_N)(m_{\chi_1} + m_L)}{y^2} = \frac{2\left(m_{\chi_1}^2 + m_{\chi_1}(m_L - m_N) - m_L m_N\right)}{y^2}.$$
   Defining $\xi = m_N/m_{\chi_1} \in (0, 1)$ and $\eta = m_L/m_{\chi_1} > 1$, the exact Barbieri–Giudice sensitivities are:
   $$\Delta_{m_N} = \frac{\xi}{1-\xi}, \qquad \Delta_{m_L} = \frac{\eta}{1+\eta}, \qquad \Delta_{m_{\chi_1}} = 2 + \frac{\xi}{1-\xi} - \frac{\eta}{1+\eta} = \frac{2m_{\chi_1}(2m_{\chi_1} + m_L - m_N)}{y^2 v^2}.$$
   They obey the exact **Euler sum rule** $-\Delta_{m_N} + \Delta_{m_L} + \Delta_{m_{\chi_1}} = 2$ and, since $m_L > m_N$, the strict **quadratic lower bound** $\Delta_{m_{\chi_1}} > \frac{4 m_{\chi_1}^2}{y^2 v^2}$.
3. **Exact constrained optimum along radiative splitting $\xi/\eta = c_{\mathrm{loop}}$:** Minimizing $\Delta_{m_{\chi_1}}(\xi) = 2 + \frac{\xi}{1-\xi} - \frac{\xi}{c_{\mathrm{loop}} + \xi}$ over $\xi \in (c_{\mathrm{loop}}, 1)$ yields a unique convex interior minimum for $c_{\mathrm{loop}} < 3 - 2\sqrt{2} \approx 0.17157$:
   $$\xi_* = \frac{\sqrt{c_{\mathrm{loop}}}(1 - \sqrt{c_{\mathrm{loop}}})}{1 + \sqrt{c_{\mathrm{loop}}}}, \qquad \Delta_{m_{\chi_1}}^* = 1 + \frac{2\sqrt{c_{\mathrm{loop}}}}{1 + c_{\mathrm{loop}}}$$
   (e.g., $\Delta_{m_{\chi_1}}^* = 1.01999800$ at $c_{\mathrm{loop}} = 10^{-4}$, $1.19801980$ at $c_{\mathrm{loop}} = 10^{-2}$; for $c_{\mathrm{loop}} \ge 3 - 2\sqrt{2}$, the boundary $\eta = 1$ gives $\Delta_{m_{\chi_1}} = \frac{3}{2} + \frac{c_{\mathrm{loop}}}{1-c_{\mathrm{loop}}}$, e.g. $1.8333$ at $c_{\mathrm{loop}} = 0.25$ and $2.5000$ at $c_{\mathrm{loop}} = 0.5$, matching `data/slurm_wgc_bg.json` and grid search).
4. **Magnetic-scale vs. fine-tuning AM–GM trade-off:** Holding $y$ and $r = m_{\chi_1}/v$ fixed, set $K = y^2/(2r^2) = (1-\xi)(1+\eta)$. Then $\Delta_{m_{\chi_1}} = (1-\xi)^{-1} + (1-\xi)/K$ with $0 < 1-\xi < \min(1, K/2)$, giving the exact infimum
   $$\inf \Delta_{m_{\chi_1}} = \begin{cases} 1 + 1/K, & K \ge 2, \\ 2/K + 1/2, & K < 2. \end{cases}$$
   Raising the magnetic scale $\Lambda_{\mathrm{mag}} \sim m_{\chi_1}$ well above $v$ at fixed $y$ inevitably forces quadratic fine-tuning: e.g., at $y = 1$, $m_{\chi_1}/v = 10$ requires $\Delta_{m_{\chi_1}} \ge 400.5$ and $m_{\chi_1}/v = 50$ requires $\Delta_{m_{\chi_1}} \ge 10000.5$ (`data/slurm_wgc_bg.json`).

---

## Primary-Source Audit (12 arXiv Versions Inspected Directly)

All 12 arXiv PDFs and LaTeX e-prints were downloaded into private scratch (excluded from this repository) and inspected visually page-by-page. Publisher PDFs for *Eur. Phys. J. C* 83, 825 (2023) and *Mod. Phys. Lett. A* 40, No. 21n22, 2550076 (2025) returned Cloudflare HTTP 403 and were **not** bypassed; their open-access arXiv versions were verified directly.

### Checked by calculation (`verify.py` + `uvir_ew.cpp`, zero hardcoded booleans)

| Source | Printed locator | Result |
| --- | --- | --- |
| `2611.30764v1` | Eq. (B.10), p. 21 (PDF p. 22) | Missing factor of $1/4$ on $\delta\rho_Z^4/\Lambda_B^4$ (`printed/exact = 4`) |
| `2611.30764v1` | Eq. (3.39), p. 16 (PDF p. 17) | Missing factor of $1/2$ in exponent $e^{-\frac{1}{2}Z(3r_0/\ell_\ast)^2}$ (`printed/exact = 2`) |
| `2611.30764v1` | Eqs. (B.11)–(B.12), pp. 21–22 (PDF pp. 22–23) | All `23/23` terms verified exact by explicit 4-tensor SymPy expansion |
| `2611.30764v1` | p. 16 above Eq. (3.38) | `Ein` counterexample $a_2 = 2\,\mathrm{Ein}(\zeta)$ suppresses the 3 tested core ratios on both exact-source ($\mathcal{E}>0, \bar\rho'>0$, assumed $\bar\rho(0)=0$) and reversed-source ($\mathcal{E}<0, \bar\rho'<0$, assumed $\bar\rho(\infty)=v$) patches while $a=\zeta$ fails |
| `2209.03305v2` | Eq. (6), p. 4 | Brane/bulk dichotomy holds at $M_D = 10^9\,\mathrm{GeV}$; $\Lambda_{\mathrm{bulk}} > 2\,\mathrm{TeV}$ for all $n=1\text{–}6$; $n=1$ $R^{-1} = 1.06\times 10^{-9}\,\mathrm{GeV}$ |
| `2205.05708v1` | Eq. (21), p. 18 | Veltman coefficient verified (`-3.448443` at illustrative $\overline{\mathrm{MS}}(m_t)$ couplings) |
| `1904.08426v1` | Eqs. (2.15)–(2.18), p. 12 (PDF p. 13) | Exact factorization, Euler sum rule minus 2 $= 0$, and constrained optimum verified |

### Manual reading only (visual PDF inspection; not encoded as numeric assertions)

- `2205.05708v1` p. 5 Eq. (3): `=\simeq` typo; p. 27: prints `q M_Pl` instead of `g M_Pl` (cf. `1402.2287v2` Eq. (2) uses `q`, `1904.08426v1` Eq. (1.2) uses `g`); p. 29: `"Self-ordered criticality"` typo.
- `2209.03305v2` p. 2: `10^{2.5} eV` sign typo (should be `10^{-2.5} eV`); p. 3: `"11 orders of magnitude"` refers to the linear ratio $\Lambda/M_{\mathrm{Pl}}$ rather than quadratic $(\Lambda/M_{\mathrm{Pl}})^2$.
- `2209.03305v1` p. 5: dimensionally inconsistent $\Lambda \sim (M_{\mathrm{Pl}})^{1/3} \sim 10^6\,\mathrm{GeV}$ (removed in v2).
- `2611.30764v1` printed p. 20 (PDF p. 21) Eq. (B.6): mismatched `\left[ ... \right\}` brace; printed pp. 21–22: omitted integration constant $c_0$ in $\bar\rho(r_0)$.
- `1904.08426v1` printed p. 12 (PDF p. 13): blank `(2.19)` LaTeX artifact; printed p. 8 (PDF p. 9): $SU(2)_{B-L}$ $\mathbf{4}$-plet adds 9 extra families.
- `1607.07422v1` p. 12 Eq. (6): verbatim quote *"The gauge structure, which plays no role in this discussion, has been ignored."*
- `1909.01365v1` printed p. 23 (PDF p. 24) Eq. (5.5): softly broken noncommutative Wess–Zumino model (quadratic UV/IR pole absent when fermion cancels quadratic divergence).
- `2511.01739v4` printed pp. 33–36 (PDF pp. 34–37, *JHEP* 03 (2026) 230): Yukawa and conformal-like chameleon screening context.
- *Eur. Phys. J. C* 83, 825 (2023) & *Mod. Phys. Lett. A* 40, No. 21n22, 2550076 (2025): publisher PDFs blocked by Cloudflare HTTP 403; arXiv versions inspected directly.

## Verification & Tamper Resistance

- `verify.py` refuses both `python3 -O` and `PYTHONOPTIMIZE=1` (`if not __debug__: raise RuntimeError(...)`).
- All 34 independent tamper mutations in `verify.py` are verified to raise `AssertionError` (`TAMPER_TESTS_REJECTED=34/34`).
- Slurm double-run (`verify.sh --write-artifacts` followed by `verify.sh`, rev-2): Job `64070447` (`00:00:19`, `ExitCode 0:0`, `0` bytes stderr, `DOUBLE_RUN_BYTE_IDENTICAL=True`, `PYTHON3_O_REFUSED=True`, `PYTHONOPTIMIZE_REFUSED=True`, `TAMPER_TESTS_REJECTED=34/34`). Maximum C++17 vs. 80-dps `mpmath` relative discrepancies: Theorem 1 `3.057e-14`, Theorem 2 `2.500e-15`, Theorem 3 `2.338e-12`, Theorem 4 `1.984e-16`.
- Fresh remote `clean-clone` replay: Executed at the pinned commit SHA on Slurm CPU (exact job ID and checksum match recorded in the Physics Commons submission issue).
- Canonical `SUMMARY_JSON`:

```json
{"claim_type": "partial_result", "interval_engine": "mpmath_iv_80dps", "primary_sources_inspected": 12, "problem": "PC-001986", "tamper_tests_rejected": "34/34", "thm1_bb_MPl_fp_n1_6_regime": "IIb", "thm1_brane_dichotomy_holds": "true", "thm1_bulk_gt_2TeV_all_n1_6": "true", "thm1_kp_ratio_lin": "4.052734e-11", "thm1_kp_ratio_sq": "1.642465e-21", "thm1_lin_fp_1e9_n3_6_regime": "IIa", "thm1_max_rel_err": "3.057e-14", "thm1_n0_gamma_ww": "1.5", "thm1_n1_Lam_bulk_actual_1e9": "6.892995e+04", "thm1_n1_Rinv_1e9_GeV": "1.059382e-09", "thm1_n2_Lam_brane_actual_1e9": "2.475067e+08", "thm1_n2_Lam_bulk_IIa_1e9": "2.931322e+05", "thm1_n2_MD_nat_I_GeV": "2.750198e+05", "thm1_n2_gamma_ww": "1.0", "thm1_n4_MD_nat_IIa_TeV": "65.41", "thm1_n5_MD_nat_IIa_TeV": "39.64", "thm1_n6_Lam_bulk_IIa_1e9": "7.029529e+06", "thm1_n6_MD_nat_IIa_TeV": "27.39", "thm1_n6_MD_nat_I_GeV": "2.068476e+04", "thm1_n6_disc_KK_gSM_GeV": "4.406456e+06", "thm1_n6_gSM_regime": "crossover_unresolved", "thm2_M_S_decouple_v2_n2_GeV": "1.374393e+17", "thm2_M_S_energy_weighted_v2_n2_GeV": "1.283348e+10", "thm2_ehat_higgs_n2_GeV": "9.955867e+07", "thm2_max_rel_err": "2.500e-15", "thm2_n2_J0": "3/4", "thm2_veltman_mt": "-3.448443", "thm3_c0_20d": "3.7081493546027438369", "thm3_c0_iv_width": "2.530e-80", "thm3_ein2_correct_src_suppressed_core": "true", "thm3_ein2_suppressed_core": "true", "thm3_ein_peak_factor": "0.45125623", "thm3_ein_zeta_star": "1.2564312086", "thm3_eq_3_39_exp_ratio": "2", "thm3_eq_B10_c4_ratio": "4", "thm3_eq_B11_B12_terms": "23", "thm3_k_ode_all_MA_gt_Lam_der4": "true", "thm3_lin_fails_core": "true", "thm3_max_rel_err": "2.338e-12", "thm3_max_zeta_exp_ode": "13.948", "thm3_ode_1pzeta_blew_up": "false", "thm3_ode_dec_blew_up": "false", "thm3_x0_vr_1e_3": "1000.00000000", "thm4_BL_Lambda_mag_max_GeV": "2.435363e-06", "thm4_BL_ewgc_direction": "m_nu <= g_{B-L} M_Pl", "thm4_D_opt_c_1e_2": "1.19801980", "thm4_D_opt_c_1e_4": "1.01999800", "thm4_max_rel_err": "1.984e-16"}
```

## References

1. N. Craig, *Naturalness: A Snowmass White Paper*, Eur. Phys. J. C **83**, 825 (2023), https://arxiv.org/abs/2205.05708 (`v1` inspected).
2. T. W. Kephart and H. Päs, *UV/IR Mixing, Causal Diamonds and the Electroweak Hierarchy Problem*, Mod. Phys. Lett. A **40**, No. 21n22, 2550076 (2025), https://arxiv.org/abs/2209.03305 (`v1` and `v2` inspected).
3. E. Berteaux and F. Nortier, *Fate of Vainshtein Screening for UV/IR Mixing with a $P(X)$ Higgs Classicalizer*, https://arxiv.org/abs/2611.30764 (`v1` inspected).
4. A. G. Cohen, D. B. Kaplan, and A. E. Nelson, *Effective Field Theory, Black Holes, and the Cosmological Constant*, Phys. Rev. Lett. **82**, 4971 (1999), https://arxiv.org/abs/hep-th/9803132 (`v2` inspected).
5. T. Banks and P. Draper, *Comments on the CKN Bound*, Phys. Rev. D **101**, 126010 (2020), https://arxiv.org/abs/1911.05778 (`v1` inspected).
6. N. Blinov and P. Draper, *Densities of States and the CKN Bound*, Phys. Rev. D **104**, 076024 (2021), https://arxiv.org/abs/2107.03530 (`v1` inspected).
7. N. Craig, I. Garcia Garcia, and S. Koren, *The Weak Scale from Weak Gravity*, JHEP **09** (2019) 081, https://arxiv.org/abs/1904.08426 (`v1` inspected).
8. C. Cheung and G. N. Remmen, *Naturalness and the Weak Gravity Conjecture*, Phys. Rev. Lett. **113**, 051601 (2014), https://arxiv.org/abs/1402.2287 (`v2` inspected).
9. G. Dvali, *Strong Coupling and Classicalization*, Subnucl. Ser. **53**, 189 (2017), https://arxiv.org/abs/1607.07422 (`v1` inspected).
10. N. Craig and S. Koren, *IR Dynamics from UV Divergences: UV/IR Mixing, NCFT, and the Hierarchy Problem*, JHEP **03** (2020) 037, https://arxiv.org/abs/1909.01365 (`v1` inspected).
11. F. Nortier, *Light scalars in light of UV/IR mixing: classicalization via synergy between Vainshtein and chameleon screenings*, JHEP **03** (2026) 230, https://arxiv.org/abs/2511.01739 (`v4` inspected).
